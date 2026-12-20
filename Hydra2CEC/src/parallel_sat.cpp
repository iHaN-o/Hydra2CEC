#include "Hydra2CEC.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <deque>
#include <limits>
#include <memory>
#include <mutex>

struct SatClause {
    int lbd = 0;
    std::vector<int> lits;

    SatClause(int clause_lbd, int size) : lbd(clause_lbd), lits(size) {}
};

struct SatBucket {
    std::vector<std::vector<std::shared_ptr<SatClause>>> bucket;
    int percent = 0;

    void add(std::shared_ptr<SatClause> clause, int share_lits) {
        int size = static_cast<int>(clause->lits.size());
        if (size <= 0 || size > share_lits) return;
        while (size > static_cast<int>(bucket.size())) bucket.emplace_back();
        if (size * (static_cast<int>(bucket[size - 1].size()) + 1) <= share_lits)
            bucket[size - 1].push_back(clause);
    }

    std::vector<std::shared_ptr<SatClause>> collect(int share_lits) {
        std::vector<std::shared_ptr<SatClause>> res;
        int space = share_lits;
        for (int i = 0; i < static_cast<int>(bucket.size()); ++i) {
            int num = space / (i + 1);
            if (!num) break;
            if (num > static_cast<int>(bucket[i].size())) num = bucket[i].size();
            space -= num * (i + 1);
            while (num--) {
                res.push_back(bucket[i].back());
                bucket[i].pop_back();
            }
        }
        percent = share_lits ? (share_lits - space) * 100 / share_lits : 0;
        return res;
    }

    void clear() {
        for (auto& clauses : bucket) clauses.clear();
    }
};

struct SatSharing {
    std::mutex mtx;
    std::vector<SatBucket> buckets;
    int share_lits = 1500;
    int share_intv_ms = 500;

    SatSharing(int n, int lits, int intv) : buckets(n), share_lits(lits), share_intv_ms(intv) {}
};

struct SatSolverState {
    Hydra2CEC* S = nullptr;
    RunningTask* task = nullptr;
    int rank = -1;
    int lbd_limit = 2;
    int filter_lbd = 1;
    kissat* solver = nullptr;
    std::mutex import_mtx;
    std::deque<std::shared_ptr<SatClause>> import_queue;
    std::vector<std::shared_ptr<SatClause>> learned;
    std::chrono::steady_clock::time_point last_share;
};

namespace {

constexpr int kTrueSatLiteral = std::numeric_limits<int>::max();

class SignedEquivalences {
    std::vector<int> parent;

public:
    SignedEquivalences(int maxvar, const std::vector<int>& nodes) : parent(maxvar + 1, 0) {
        for (int node : nodes) parent[node] = node;
    }

    bool contains(int lit) const { return parent[std::abs(lit)] != 0; }

    int representative(int lit) {
        int node = std::abs(lit);
        int root = node;
        bool inverted = false;
        while (parent[root] != root) {
            inverted ^= parent[root] < 0;
            root = std::abs(parent[root]);
        }
        int result = inverted == (lit < 0) ? root : -root;
        while (node != root) {
            int next = parent[node];
            parent[node] = inverted ? -root : root;
            inverted ^= next < 0;
            node = std::abs(next);
        }
        return result;
    }

    bool merge(int a, int b) {
        a = representative(a);
        b = representative(b);
        if (std::abs(a) > std::abs(b)) std::swap(a, b);
        if (a == -b) return false;
        // The first node in topological order keeps its defining gate.
        if (a != b) parent[std::abs(b)] = (a < 0) == (b < 0) ? std::abs(a) : -std::abs(a);
        return true;
    }
};

struct ReducedGate {
    unsigned a = 0;
    unsigned b = 0;
    int type = UNUSE; // Primary input when there is no defining gate.
};

void append_reduced_gate_cnf(std::vector<int>& cnf, int type, int u, int a, int b) {
    if (type == And) {
        cnf.insert(cnf.end(), {-u, a, 0, -u, b, 0, -a, -b, u, 0});
    } else {
        cnf.insert(cnf.end(), {-a, -b, -u, 0, -a, b, u, 0, a, -b, u, 0, a, b, -u, 0});
    }
}

bool encode_reduced_final_sat(const Hydra2CEC& controller, RunningTask& rt,
                              std::vector<int>& cnf,
                              const std::vector<std::pair<int, int>>& proven_pairs) {
    if (proven_pairs.empty() || rt.sat_base_nodes.empty() || rt.sat_base_nodes.front() == 0)
        return false;

    const auto& nodes = rt.sat_base_nodes;
    SignedEquivalences equivalences(controller.maxvar, nodes);
    for (auto [a, b] : proven_pairs) {
        if (equivalences.contains(a) && equivalences.contains(b) && !equivalences.merge(a, b))
            return false;
    }

    int output = equivalences.representative(controller.output >> 1);
    if (controller.output & 1) output = -output;
    std::vector<unsigned char> needed(controller.maxvar + 1, 0);
    needed[std::abs(output)] = 1;
    for (auto it = nodes.rbegin(); it != nodes.rend(); ++it) {
        int node = *it;
        if (!needed[node]) continue;
        const auto& gate = controller.gate[controller.cell[node].gate];
        if (!gate.ins) continue;
        // Keep the original encoding for cones without topological numbering.
        if (gate.ins != 2 || std::abs(gate[0]) >= node || std::abs(gate[1]) >= node)
            return false;
        for (int lit : gate.in)
            needed[std::abs(equivalences.representative(lit))] = 1;
    }

    // Use AIG literals here so inversion and the two constants have distinct encodings.
    std::vector<unsigned> aliases(controller.maxvar + 1, 0);
    auto reduced_literal = [&](int lit) {
        return aliases[std::abs(lit)] ^ static_cast<unsigned>(lit < 0);
    };
    std::vector<ReducedGate> graph(1);
    std::unordered_map<uint64_t, unsigned> unique_ands, unique_xors;
    for (int node : nodes) {
        if (!needed[node]) continue;
        const auto& gate = controller.gate[controller.cell[node].gate];
        unsigned next = static_cast<unsigned>(graph.size()) << 1;
        if (!gate.ins) {
            aliases[node] = next;
            graph.emplace_back();
            continue;
        }

        unsigned a = reduced_literal(equivalences.representative(gate[0]));
        unsigned b = reduced_literal(equivalences.representative(gate[1]));
        if (a > b) std::swap(a, b);
        unsigned phase = 0;
        if (gate.type == And) {
            if (a == 0 || a == (b ^ 1)) continue;
            if (a == 1 || a == b) {
                aliases[node] = b;
                continue;
            }
        } else {
            phase = (a ^ b) & 1;
            a &= ~1u;
            b &= ~1u;
            if (a == 0 || a == b) {
                aliases[node] = (a == b ? 0 : b) ^ phase;
                continue;
            }
        }

        uint64_t key = (static_cast<uint64_t>(a) << 32) | b;
        auto& unique = gate.type == And ? unique_ands : unique_xors;
        auto [pos, inserted] = unique.try_emplace(key, next);
        if (inserted) graph.push_back({a, b, gate.type});
        aliases[node] = pos->second ^ phase;
    }

    unsigned reduced_output = reduced_literal(output);
    std::vector<int> local_variables(graph.size(), 0);
    if (reduced_output > 1) local_variables[reduced_output >> 1] = -1;
    for (size_t i = graph.size(); --i > 0;) {
        if (local_variables[i] && graph[i].type != UNUSE) {
            local_variables[graph[i].a >> 1] = -1;
            local_variables[graph[i].b >> 1] = -1;
        }
    }

    int variable_count = 0;
    size_t cnf_size = 2;
    for (size_t i = 1; i < graph.size(); ++i) {
        if (!local_variables[i]) continue;
        local_variables[i] = ++variable_count;
        if (graph[i].type == And) cnf_size += 10;
        if (graph[i].type == Xor) cnf_size += 16;
    }
    auto sat_literal = [&](unsigned lit) {
        int var = local_variables[lit >> 1];
        return (lit & 1) ? -var : var;
    };
    cnf.reserve(cnf_size);
    for (size_t i = 1; i < graph.size(); ++i) {
        const auto& gate = graph[i];
        if (local_variables[i] && gate.type != UNUSE)
            append_reduced_gate_cnf(cnf, gate.type, local_variables[i], sat_literal(gate.a), sat_literal(gate.b));
    }
    if (reduced_output > 1) cnf.push_back(sat_literal(reduced_output));
    if (reduced_output != 1) cnf.push_back(0);

    rt.reduced_sat_literals.resize(controller.maxvar + 1);
    for (int node : nodes) {
        int rep = equivalences.representative(node);
        if (!needed[std::abs(rep)]) continue;
        unsigned lit = reduced_literal(rep);
        rt.reduced_sat_literals[node] =
            lit > 1 ? sat_literal(lit) : (lit ? kTrueSatLiteral : -kTrueSatLiteral);
    }
    std::vector<int>().swap(rt.sat_base_nodes);
    return true;
}

void enqueue_clause(std::shared_ptr<SatSolverState> state, std::shared_ptr<SatClause> clause) {
    std::lock_guard<std::mutex> lock(state->import_mtx);
    state->import_queue.push_back(clause);
}

void enqueue_clauses(std::shared_ptr<SatSolverState> state,
                     const std::vector<std::shared_ptr<SatClause>>& clauses) {
    if (clauses.empty()) return;
    std::lock_guard<std::mutex> lock(state->import_mtx);
    state->import_queue.insert(state->import_queue.end(), clauses.begin(), clauses.end());
}

bool equivalence_relevant_to_task(const RunningTask& task,
                                  std::pair<int, int> p) {
    return task.has_sat_base_node(p.first) && task.has_sat_base_node(p.second);
}

void add_equivalence_to_solver(kissat* solver, RunningTask& task,
                               std::pair<int, int> p) {
    int first = task.map_sat_literal(p.first);
    int second = task.map_sat_literal(p.second);
    kissat_add(solver, -first);
    kissat_add(solver, second);
    kissat_add(solver, 0);
    kissat_add(solver, first);
    kissat_add(solver, -second);
    kissat_add(solver, 0);
}

std::shared_ptr<SatClause> make_external_lemma_clause(int a, int b) {
    auto clause = std::make_shared<SatClause>(2, 2);
    clause->lits[0] = a;
    clause->lits[1] = b;
    return clause;
}

void enqueue_equivalence_to_state(std::shared_ptr<SatSolverState> state, std::pair<int, int> p) {
    int first = state->task->map_sat_literal(p.first);
    int second = state->task->map_sat_literal(p.second);
    enqueue_clause(state, make_external_lemma_clause(-first, second));
    enqueue_clause(state, make_external_lemma_clause(first, -second));
}

// The original IDs of surviving nodes resolve to the shared reduced CNF.
template <typename Emit>
void emit_reduced_equivalence(const RunningTask& task, std::pair<int, int> pair, Emit emit) {
    auto map_literal = [&](int lit) {
        int mapped = task.reduced_sat_literals[std::abs(lit)];
        return lit < 0 ? -mapped : mapped;
    };
    int first = map_literal(pair.first);
    int second = map_literal(pair.second);
    // A removed node has no variable in the reduced formula.
    if (!first || !second || first == second) return;
    auto emit_clause = [&](int a, int b) {
        if (a == -b || a == kTrueSatLiteral || b == kTrueSatLiteral) return;
        if (a == -kTrueSatLiteral) std::swap(a, b);
        const int lits[]{a, b};
        int size = a == -kTrueSatLiteral ? 0 : 1;
        if (b != -kTrueSatLiteral && b != a) ++size;
        emit(lits, size);
    };
    emit_clause(-first, second);
    emit_clause(first, -second);
}

std::shared_ptr<SatClause> make_reduced_lemma_clause(const int* literals, int size) {
    auto clause = std::make_shared<SatClause>(2, size);
    std::copy_n(literals, size, clause->lits.begin());
    return clause;
}

void share_clauses(SatSolverState* state, std::vector<std::shared_ptr<SatClause>>& clauses) {
    RunningTask* rt = state->task;
    if (!rt || !rt->sat_sharing || clauses.empty()) return;

    auto sharing = rt->sat_sharing;
    auto now = std::chrono::steady_clock::now();
    auto& last = state->last_share;
    if (last.time_since_epoch().count() &&
        std::chrono::duration_cast<std::chrono::milliseconds>(now - last).count() < sharing->share_intv_ms)
        return;
    last = now;

    std::vector<std::shared_ptr<SatClause>> exported;
    {
        std::lock_guard<std::mutex> lock(sharing->mtx);
        if (state->rank < 0 || state->rank >= static_cast<int>(sharing->buckets.size())) return;

        auto& bucket = sharing->buckets[state->rank];
        while (!clauses.empty()) {
            bucket.add(clauses.back(), sharing->share_lits);
            clauses.pop_back();
        }
        exported = bucket.collect(sharing->share_lits);

        int percent = bucket.percent;
        if (percent < 75) state->lbd_limit++;
        if (percent > 98 && state->lbd_limit > 2) state->lbd_limit--;
        bucket.clear();
    }

    std::vector<int> tids = rt->snapshot_tids();
    for (int rank = 0; rank < static_cast<int>(tids.size()); ++rank) {
        if (rank == state->rank) continue;
        auto target = state->S->thread_data[tids[rank]].sat_state;
        if (!target) continue;
        enqueue_clauses(target, exported);
    }
}

void sat_export_callback(void* data, cvec* clause, int lbd) {
    auto* state = static_cast<SatSolverState*>(data);
    if (!state || !state->task || !clause || clause->sz <= 0) return;
    if (state->task->stop.load() || state->S->global_terminate.load()) return;
    if (state->filter_lbd && lbd > state->lbd_limit) return;

    auto out = std::make_shared<SatClause>(lbd, clause->sz);
    for (int i = 0; i < clause->sz; ++i) out->lits[i] = clause->data[i];
    state->learned.push_back(out);
    share_clauses(state, state->learned);
}

int sat_export_filter_callback(void* data, int size, int lbd) {
    auto* state = static_cast<SatSolverState*>(data);
    if (!state || !state->task || size <= 0 || size > state->S->sat_share_lits) return 0;
    if (state->task->stop.load() || state->S->global_terminate.load()) return 0;
    return !state->filter_lbd || lbd <= state->lbd_limit;
}

int sat_import_callback(void* data, cvec* clause, int* lbd) {
    auto* state = static_cast<SatSolverState*>(data);
    if (!state || !clause) return -1;
    if (state->task && (state->task->stop.load() || state->S->global_terminate.load())) return -1;

    std::shared_ptr<SatClause> in;
    {
        std::lock_guard<std::mutex> lock(state->import_mtx);
        if (state->import_queue.empty()) return -1;
        in = state->import_queue.front();
        state->import_queue.pop_front();
    }

    for (int lit : in->lits) cvec_push(clause, lit);
    *lbd = in->lbd;
    return 1;
}

void clear_import_queue(std::shared_ptr<SatSolverState> state) {
    std::lock_guard<std::mutex> lock(state->import_mtx);
    state->import_queue.clear();
}

}

void Hydra2CEC::init_parallel_sat_threads() {
    for (int i = 0; i < thread_num; ++i) {
        if (!thread_data[i].sat_state) thread_data[i].sat_state = std::make_shared<SatSolverState>();
        thread_data[i].sat_state->S = this;
    }
}

void Hydra2CEC::initialize_sat_sharing(RunningTask& rt) {
    rt.sat_sharing = std::make_shared<SatSharing>(
        rt.thread_count(), sat_share_lits, sat_share_intv_ms);
}

void Hydra2CEC::prepare_sat_encoding(RunningTask& rt) {
    rt.sat_base_nodes = task[rt.task_id]->fanin_cone;
    std::sort(rt.sat_base_nodes.begin(), rt.sat_base_nodes.end());
    rt.sat_extra_nodes.reserve(64);
}

void Hydra2CEC::resize_parallel_sat_task(RunningTask& rt, int threads) {
    if (!rt.sat_sharing || threads <= 0) return;
    std::lock_guard<std::mutex> lock(rt.sat_sharing->mtx);
    rt.sat_sharing->buckets.resize(threads);
}

int Hydra2CEC::encode_sat_task(RunningTask& rt, std::vector<int>& cnf) {
    int id = rt.task_id;
    cnf.clear();
    if (id == static_cast<int>(task.size()) - 1) {
        auto proven_pairs = verified_pairs.snapshot();
        if (encode_reduced_final_sat(*this, rt, cnf, proven_pairs))
            return static_cast<int>(proven_pairs.size());
    }
    cnf.reserve(static_cast<size_t>(estimate_sat_literal_count(id)) + 8);
    int x = task[id]->u, y = task[id]->v;
    for (int global_u : task[id]->fanin_cone) {
        auto& gt = gate[cell[global_u].gate];
        if (gt.ins == 0) continue;
        int u = rt.map_sat_literal(global_u);
        if (gt.ins == 1 && x != y) {
            int a = rt.map_sat_literal(gt[0]);
            cnf.push_back(u), cnf.push_back(-a), cnf.push_back(0);
            cnf.push_back(-u), cnf.push_back(a), cnf.push_back(0);
            continue;
        }
        int a = rt.map_sat_literal(gt[0]);
        int b = rt.map_sat_literal(gt[1]);
        if (gt.type == And) {
            cnf.push_back(-u), cnf.push_back(a), cnf.push_back(0);
            cnf.push_back(-u), cnf.push_back(b), cnf.push_back(0);
            cnf.push_back(-a), cnf.push_back(-b), cnf.push_back(u), cnf.push_back(0);
        } else {
            cnf.push_back(-a), cnf.push_back(-b), cnf.push_back(-u), cnf.push_back(0);
            cnf.push_back(-a), cnf.push_back(b), cnf.push_back(u), cnf.push_back(0);
            cnf.push_back(a), cnf.push_back(-b), cnf.push_back(u), cnf.push_back(0);
            cnf.push_back(a), cnf.push_back(b), cnf.push_back(-u), cnf.push_back(0);
        }
    }

    auto proven_pairs = verified_pairs.snapshot();
    int encoded_pairs = static_cast<int>(proven_pairs.size());
    cnf.reserve(cnf.size() + proven_pairs.size() * 6 + 8);
    for (auto p : proven_pairs) {
        if (equivalence_relevant_to_task(rt, p)) {
            int local_a = rt.map_sat_literal(p.first);
            int local_b = rt.map_sat_literal(p.second);
            cnf.push_back(-local_a), cnf.push_back(local_b), cnf.push_back(0);
            cnf.push_back(local_a), cnf.push_back(-local_b), cnf.push_back(0);
        }
    }

    if (x != y) {
        int local_x = rt.map_sat_literal(x);
        int local_y = rt.map_sat_literal(y);
        cnf.push_back(-local_x), cnf.push_back(-local_y), cnf.push_back(0);
        cnf.push_back(local_x), cnf.push_back(local_y), cnf.push_back(0);
    } else {
        int o = output >> 1;
        int local_o = rt.map_sat_literal(o);
        if (output & 1) cnf.push_back(-local_o), cnf.push_back(0);
        else cnf.push_back(local_o), cnf.push_back(0);
    }
    return encoded_pairs;
}

void Hydra2CEC::terminate_task_solvers(const RunningTask& rt) {
    std::vector<int> tids = rt.snapshot_tids();
    std::lock_guard<std::mutex> lock(sat_solver_mutex);
    for (int tid : tids) {
        kissat* solver = worker[tid]->ksolver;
        if (solver && worker[tid]->solving_state == 1) kissat_terminate(solver);
    }
}

void Hydra2CEC::stage_verified_pairs_for_running_sat(
    const std::vector<std::pair<int, int>>& pairs) {
    if (pairs.empty()) return;

    pending_sat_lemma_batch batch;
    batch.pairs = pairs;
    batch.targets.reserve(thread_num);
    std::lock_guard<std::mutex> lock(sat_solver_mutex);
    for (int tid = 0; tid < thread_num; ++tid) {
        if (worker[tid]->solving_engine != 0 || worker[tid]->solving_state != 1) continue;
        auto state = thread_data[tid].sat_state;
        if (!state || !state->task || state->solver == nullptr) continue;
        batch.targets.emplace_back(tid, state->task->task_id);
    }
    if (!batch.targets.empty()) {
        pending_sat_lemma_batches.push_back(std::move(batch));
    }
}

void Hydra2CEC::flush_verified_pairs_to_running_sat() {
    if (pending_sat_lemma_batches.empty()) return;
    if (global_terminate.load()) {
        pending_sat_lemma_batches.clear();
        return;
    }

    auto batches = std::move(pending_sat_lemma_batches);
    pending_sat_lemma_batches.clear();

    struct TargetTask {
        RunningTask* task;
        std::vector<std::shared_ptr<SatSolverState>> states;
    };
    std::lock_guard<std::mutex> lock(sat_solver_mutex);
    for (auto& batch : batches) {
        std::vector<TargetTask> targets;
        std::unordered_map<RunningTask*, size_t> target_indices;
        for (auto [tid, task_id] : batch.targets) {
            if (tid < 0 || tid >= thread_num) continue;
            if (worker[tid]->solving_engine != 0 ||
                worker[tid]->solving_state != 1) continue;
            auto state = thread_data[tid].sat_state;
            if (!state || !state->task || state->solver == nullptr ||
                state->task->task_id != task_id) continue;
            RunningTask* target = state->task;
            auto [it, inserted] = target_indices.emplace(target, targets.size());
            if (inserted) {
                targets.push_back({target, {}});
            }
            targets[it->second].states.push_back(std::move(state));
        }

        for (auto& target : targets) {
            std::vector<std::shared_ptr<SatClause>> clauses;
            clauses.reserve(batch.pairs.size() * 2);
            if (target.task->reduced_sat_literals.empty()) {
                for (auto p : batch.pairs) {
                    if (!equivalence_relevant_to_task(*target.task, p)) continue;
                    int first = target.task->map_sat_literal(p.first);
                    int second = target.task->map_sat_literal(p.second);
                    clauses.push_back(make_external_lemma_clause(-first, second));
                    clauses.push_back(make_external_lemma_clause(first, -second));
                }
            } else {
                for (auto pair : batch.pairs) {
                    emit_reduced_equivalence(*target.task, pair, [&](const int* literals, int size) {
                        clauses.push_back(make_reduced_lemma_clause(literals, size));
                    });
                }
            }
            for (auto& state : target.states) {
                enqueue_clauses(state, clauses);
            }
        }
    }
}

int Hydra2CEC::solve_sat_cnf(int thread_id, int local_rank, RunningTask& rt) {
    auto state = thread_data[thread_id].sat_state;
    if (!state) {
        state = std::make_shared<SatSolverState>();
        thread_data[thread_id].sat_state = state;
    }

    clear_import_queue(state);
    state->S = this;
    state->rank = local_rank;
    state->task = &rt;
    state->lbd_limit = sat_lbd_limit;
    state->filter_lbd = sat_filter_lbd;
    state->learned.clear();
    state->last_share = {};

    kissat* solver = kissat_init();
    kissat_set_option(solver, "quiet", 1);
    kissat_set_option(solver, "check", 0);
    // Dynamic equivalence lemmas use original circuit ids, so keep them active.
    kissat_set_option(solver, "preprocess", 0);
    kissat_set_option(solver, "eliminate", 0);
    kissat_set_option(solver, "simplify", 0);
    kissat_set_option(solver, "seed", thread_id + 1);
    kissat_set_option(solver, "phase", thread_id & 1);
    int task_threads = rt.thread_count();
    if (task_threads == 1 || task_threads == 2) {
        kissat_set_option(solver, "stable", 0);
        kissat_set_option(solver, "reduceint", 500);
        kissat_set_option(solver, "randec", 0);
        kissat_set_option(solver, "phase", task_threads == 1 ? 0 : (local_rank & 1));
    }
    if (task_threads > 1) {
        kissat_set_option(solver, "threads", task_threads);
        kissat_set_prs_export_clause_function(solver, sat_export_callback, state.get());
        kissat_set_prs_export_clause_filter_function(
            solver, sat_export_filter_callback, state.get());
    }
    kissat_set_prs_import_clause_function(solver, sat_import_callback, state.get());
    {
        std::lock_guard<std::mutex> lock(sat_solver_mutex);
        state->solver = solver;
        worker[thread_id]->ksolver = solver;
    }

    for (int lit : rt.cnf) kissat_add(solver, lit);

    int direct_begin = rt.encoded_verified_pairs;
    auto direct_pairs = verified_pairs.snapshot(direct_begin);
    int direct_end = direct_begin + static_cast<int>(direct_pairs.size());
    if (rt.reduced_sat_literals.empty()) {
        for (auto p : direct_pairs) {
            if (!equivalence_relevant_to_task(rt, p)) continue;
            add_equivalence_to_solver(solver, rt, p);
        }
    } else {
        for (auto pair : direct_pairs) {
            emit_reduced_equivalence(rt, pair, [&](const int* literals, int size) {
                for (int i = 0; i < size; ++i) kissat_add(solver, literals[i]);
                kissat_add(solver, 0);
            });
        }
    }

    {
        std::lock_guard<std::mutex> lock(sat_solver_mutex);
        worker[thread_id]->solving_engine = 0;
        worker[thread_id]->solving_state = 1;
    }

    auto enqueue_pairs = verified_pairs.snapshot(direct_end);
    if (rt.reduced_sat_literals.empty()) {
        for (auto p : enqueue_pairs) {
            if (!equivalence_relevant_to_task(rt, p)) continue;
            enqueue_equivalence_to_state(state, p);
        }
    } else {
        for (auto pair : enqueue_pairs) {
            emit_reduced_equivalence(rt, pair, [&](const int* literals, int size) {
                enqueue_clause(state, make_reduced_lemma_clause(literals, size));
            });
        }
    }

    int raw = -1;
    if (!rt.stop.load() && !global_terminate.load()) raw = kissat_solve(solver);
    {
        std::lock_guard<std::mutex> lock(sat_solver_mutex);
        worker[thread_id]->solving_state = 0;
    }

    int eq = -1;
    if (raw == 20) eq = 1;
    else if (raw == 10) eq = 0;

    if (eq != -1) {
        int old = -1;
        if (rt.result.compare_exchange_strong(old, eq)) {
            rt.stop.store(1);
            terminate_task_solvers(rt);
        }
    }

    {
        std::lock_guard<std::mutex> lock(sat_solver_mutex);
        state->solver = nullptr;
        worker[thread_id]->ksolver = nullptr;
    }
    kissat_release(solver);
    state->task = nullptr;
    clear_import_queue(state);
    state->learned.clear();
    return eq;
}
