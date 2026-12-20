#include "Hydra2CEC.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <queue>

#include "omp.h"

namespace {

int floor_power_of_two(int value) {
    int res = 1;
    while ((res << 1) <= value) res <<= 1;
    return res;
}

const unsigned long long kEpsCapDivisor = 32;

int eps_thread_cap(Hydra2CEC* S, int task_id, int limit) {
    limit = floor_power_of_two(limit);
    int extra_len = static_cast<int>(S->task[task_id]->PI.size()) - S->maxR;
    if (extra_len <= 0) return 1;
    if (extra_len >= 63) return limit;

    unsigned long long rounds = 1ULL << extra_len;
    unsigned long long useful = rounds / kEpsCapDivisor;
    if (useful < 1) useful = 1;
    if (useful > static_cast<unsigned long long>(limit)) useful = limit;
    return floor_power_of_two(static_cast<int>(useful));
}

double sat_marginal_value(int current_threads, int next_threads) {
    int added_threads = next_threads - current_threads;
    double gain = std::log2(1.0 + next_threads) -
                  std::log2(1.0 + current_threads);
    return gain / added_threads;
}

unsigned long long mix_hash(unsigned long long value) {
    value ^= value >> 30;
    value *= 0xbf58476d1ce4e5b9ULL;
    value ^= value >> 27;
    value *= 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

struct StructurePairKey {
    unsigned long long first_hash;
    unsigned long long second_hash;
    int first_size;
    int second_size;

    bool operator==(const StructurePairKey& other) const {
        return first_hash == other.first_hash && second_hash == other.second_hash &&
               first_size == other.first_size && second_size == other.second_size;
    }
};

struct StructurePairKeyHash {
    size_t operator()(const StructurePairKey& key) const {
        unsigned long long hash = mix_hash(key.first_hash ^ (key.second_hash << 1));
        hash ^= mix_hash(static_cast<unsigned long long>(key.first_size) << 32 |
                         static_cast<unsigned int>(key.second_size));
        return static_cast<size_t>(hash);
    }
};

}

void Hydra2CEC::initialize_task_pool() {
    memset(use1, 0, sizeof(int) * (maxvar + 1));
    memset(use2, 0, sizeof(int) * (maxvar + 1));

    std::vector<unsigned long long> structure_hash(maxvar + 1);
    constexpr unsigned long long kLeafHash = 0x243f6a8885a308d3ULL;
    constexpr unsigned long long kNegativeHash = 0x9e3779b97f4a7c15ULL;
    for (int node = 1; node <= maxvar; ++node) {
        const auto& current_gate = gate[cell[node].gate];
        if (current_gate.ins == 0) {
            structure_hash[node] = kLeafHash;
            continue;
        }
        assert(current_gate.ins == 2);
        unsigned long long lhs = structure_hash[abs(current_gate[0])];
        unsigned long long rhs = structure_hash[abs(current_gate[1])];
        if (current_gate[0] < 0) lhs ^= kNegativeHash;
        if (current_gate[1] < 0) rhs ^= kNegativeHash;
        if (lhs > rhs) std::swap(lhs, rhs);
        structure_hash[node] = mix_hash(
            lhs ^ (mix_hash(rhs) << 1) ^
            (static_cast<unsigned long long>(current_gate.type) + 1) * kNegativeHash);
    }

    auto pair_key = [&](int u, int v) {
        StructurePairKey key{structure_hash[u], structure_hash[v], size[u], size[v]};
        if (std::tie(key.first_size, key.first_hash) >
            std::tie(key.second_size, key.second_hash)) {
            std::swap(key.first_hash, key.second_hash);
            std::swap(key.first_size, key.second_size);
        }
        return key;
    };
    std::unordered_map<StructurePairKey, std::vector<int>, StructurePairKeyHash> task_buckets;
    task_buckets.reserve(equal_pairs.size());

    for (int i = 0; i < equal_pairs.size(); i++) {
        int u1 = equal_pairs[i].second.first;
        int v1 = equal_pairs[i].second.second;
        if (size[u1] + size[v1] < ignore_size) continue;

        int flag = 0;
        auto key = pair_key(u1, v1);
        auto& candidates = task_buckets[key];
        for (int j : candidates) {
            int u2 = task[j]->u;
            int v2 = task[j]->v;
            bool same_order = size[u1] == size[u2] && size[v1] == size[v2];
            if (same_order ? compare_task_structures(u1, v1, u2, v2)
                           : compare_task_structures(u1, v1, v2, u2)) {
                flag = 1;
                task[j]->struct_equal.push_back(std::make_pair(u1, v1));
                break;
            }
        }
        if (!flag) {
            verify_task* newtask = new verify_task(u1, v1);
            task.push_back(newtask);
            candidates.push_back(static_cast<int>(task.size()) - 1);
        }
    }
    verify_task* newtask = new verify_task(output>>1, output>>1);
    task.push_back(newtask);
    
}

void Hydra2CEC::build_tbg() {
    int tasks = task.size();
    #pragma omp parallel for schedule(guided, 128)
    for (int i = 0; i < tasks; i++) {
        if (task[i]->engine == EPS) {
            task[i]->cost.store(0.0);
            continue;
        }

        int id = omp_get_thread_num();
        bool has_partial_dependency = false;
        for (auto [task_id, counts] : task[i]->fanin_task) {
            if (task_id != i && counts == 1) {
                has_partial_dependency = true;
                break;
            }
        }

        int stamp = 0;
        int* marks = nullptr;
        if (has_partial_dependency) {
            stamp = ++local_stamp[id];
            marks = used_var[id];
            for (int node : task[i]->fanin_cone) marks[node] = stamp;
        }

        for (auto [task_id, counts] : task[i]->fanin_task) {
            if (task_id == i) continue;
            int fanin_size = task[task_id]->fanin_size;
            if (counts == 2) {
                double dep = 1.0 * fanin_size * 100 / task[i]->fanin_size;
                task[i]->forward_task.push_back(task_id);
                task[i]->forward_weight.push_back(dep);
            }
            else {
                assert(counts == 1);
                auto* predecessor = task[task_id];
                double dep = 0.0;
                if (marks[abs(predecessor->u)] == stamp ||
                    marks[abs(predecessor->v)] == stamp) {
                    int overlap = 0;
                    for (int node : predecessor->fanin_cone) {
                        overlap += marks[node] == stamp;
                    }
                    dep = 50.0 * overlap / task[i]->fanin_cone.size();
                }
                task[i]->forward_task.push_back(task_id);
                task[i]->forward_weight.push_back(dep);
            }
        }
    }

    for (int i = 0; i < tasks; i++) {
        for (int j = 0; j < task[i]->forward_task.size(); j++) {
            int preid = task[i]->forward_task[j];
            double wt = task[i]->forward_weight[j];
            task[preid]->backward_task.push_back(i);
            task[preid]->backward_weight.push_back(wt);
            task[i]->cost.store(task[i]->cost.load() + wt);
            task[preid]->benefit.store(task[preid]->benefit.load() + wt);
        }
    }
}

void Hydra2CEC::determine_task_engine() {
    for (int i = 0; i < task.size(); i++) {
        node2task[task[i]->u].push_back(i);
        node2task[task[i]->v].push_back(i);
    }
    memset(used_var[0], 0, sizeof(int) * (maxvar + 1));
    int walk_stamp = 0;
    for (int i = 0; i < task.size(); i++) {
        int thread_id = 0;
        int stamp = ++walk_stamp;
        auto current = task[i];
        int u = current->u;
        int v = current->v;
        int l = 1, r = 0, connect = 0;
        queue[thread_id][++r] = abs(u), used_var[thread_id][abs(u)] = stamp;
        if (u != v) queue[thread_id][++r] = abs(v), used_var[thread_id][abs(v)] = stamp;
        int is = 0;
        while (l <= r) {
            int x = queue[thread_id][l++];
            if (is_input[x]) current->PI.push_back(x), ++is;
            for (int task_id : node2task[x]) current->fanin_task[task_id]++;
            auto& gt = gate[cell[x].gate];
            if (gt.ins == 0)  continue;
            int a = gt[0], b = gt[1];
            a = abs(a), b = abs(b);
            if (used_var[thread_id][a] != stamp)
                queue[thread_id][++r] = a, used_var[thread_id][a] = stamp;
            if (used_var[thread_id][b] != stamp)
                queue[thread_id][++r] = b, used_var[thread_id][b] = stamp;
        }
        current->fanin_size = r;
        current->fanin_cone.clear();
        for (int j = 1; j <= r; j++) {
            current->fanin_cone.push_back(queue[thread_id][j]);
        }
        current->estimated_sat_literals = estimate_sat_literal_count(i);
        if (i == static_cast<int>(task.size()) - 1 || is > eps_limit) {
            current->engine = SAT;
            continue;
        }
        for (int j = 1; j <= r; j++) {
            par[queue[thread_id][j]] = queue[thread_id][j];
            xors_bot[queue[thread_id][j]] = 0;
        }
        for (int j = 1; j <= r; j++) {
            int node = queue[thread_id][j];
            int c = cell[node].gate;
            if (is_input[node]) continue;
            if (gate[c].type == Xor) {
                int a = abs(gate[c][0]), b = abs(gate[c][1]);
                int c1 = cell[a].gate, c2 = cell[b].gate;
                if (!c1 || !c2 || gate[c1].type != Xor || gate[c2].type != Xor) continue;
                par[find_par(a)] = find_par(node);
                par[find_par(b)] = find_par(node);
            }
            else if (gate[c].type == And && is_input[abs(gate[c][0])] && is_input[abs(gate[c][1])]) {
                connect++;
            }
        }
        for (int j = 1; j <= r; j++) {
            int node = queue[thread_id][j];
            if (find_par(node) == node) continue;
            xors_bot[par[node]]++;
        }
        int mx = 0;
        for (int j = 1; j <= r; j++) {
            int node = queue[thread_id][j];
            if (xors_bot[node] <= 2) continue;
            bucket[++xors_bot[node]]++;
            mx = std::max(mx, xors_bot[node]);
        }
        double score = mx;
        double con = (is > 1) ? (2.0 * connect / (is * (is - 1))) : 0;
        for (int j = 3; j < mx; j++) {
            bucket[j + 1] += bucket[j] >> 2;
            bucket[j] %= 2;
        }
        while (mx > 0 && bucket[mx] >= 4) {
            score++;
            bucket[mx] /= 4;
        }
        for (int j = 1; j <= mx; j++) bucket[j] = 0;
        score /= (is ? 1.0 * is : 1.0);
        if (score >= 0.2 && con >= 0.25) current->engine = EPS;
        else current->engine = SAT;

        if (current->engine == EPS) {
            current->eps_eval_gates.reserve(current->fanin_cone.size());
            for (int node : current->fanin_cone) {
                int gate_id = cell[node].gate;
                if (gate_id > 0 && gate[gate_id].ins > 0 && gate[gate_id].type != UNUSE) {
                    current->eps_eval_gates.push_back(gate_id);
                }
            }
            std::sort(current->eps_eval_gates.begin(), current->eps_eval_gates.end(),
                      [&](int a, int b) {
                          return topo_index[abs(gate[a].out)] < topo_index[abs(gate[b].out)];
                      });

            std::unordered_map<int, int> remaining_uses;
            remaining_uses.reserve(current->fanin_cone.size());
            for (int gate_id : current->eps_eval_gates) {
                remaining_uses[abs(gate[gate_id][0])]++;
                remaining_uses[abs(gate[gate_id][1])]++;
            }
            remaining_uses[abs(current->u)]++;
            remaining_uses[abs(current->v)]++;

            std::unordered_map<int, int> slot_by_node;
            slot_by_node.reserve(current->fanin_cone.size());
            for (int input_id = 0; input_id < static_cast<int>(current->PI.size()); ++input_id) {
                slot_by_node[current->PI[input_id]] = input_id;
            }

            std::vector<int> free_slots;
            int next_slot = current->PI.size();
            current->eps_operations.reserve(current->eps_eval_gates.size());
            for (int gate_id : current->eps_eval_gates) {
                int lhs_lit = gate[gate_id][0];
                int rhs_lit = gate[gate_id][1];
                int lhs_node = abs(lhs_lit);
                int rhs_node = abs(rhs_lit);
                int output_node = abs(gate[gate_id].out);
                assert(slot_by_node.count(lhs_node) && slot_by_node.count(rhs_node));

                int output_slot;
                if (free_slots.empty()) {
                    output_slot = next_slot++;
                } else {
                    output_slot = free_slots.back();
                    free_slots.pop_back();
                }
                slot_by_node[output_node] = output_slot;
                current->eps_operations.push_back({
                    output_slot, slot_by_node[lhs_node], slot_by_node[rhs_node],
                    gate[gate_id].out, lhs_lit, rhs_lit, gate[gate_id].type
                });

                auto release_node = [&](int node) {
                    auto it = remaining_uses.find(node);
                    assert(it != remaining_uses.end() && it->second > 0);
                    if (--it->second == 0 &&
                        slot_by_node[node] >= static_cast<int>(current->PI.size())) {
                        free_slots.push_back(slot_by_node[node]);
                    }
                };
                release_node(lhs_node);
                release_node(rhs_node);
            }
            current->eps_slot_count = next_slot;
            current->eps_u_slot = slot_by_node.at(abs(current->u));
            current->eps_v_slot = slot_by_node.at(abs(current->v));
        }
    }
}
dynamic_candidate_key Hydra2CEC::make_dynamic_candidate_key(int task_id) const {
    auto* current = task[task_id];
    bool is_eps = current->engine == EPS;
    return {
        current->cost.load(),
        is_eps ? 0 : 1,
        is_eps ? -static_cast<long long>(current->PI.size()) : 0,
        -current->benefit.load(),
        task_id
    };
}

void Hydra2CEC::rebuild_dynamic_candidate_index() {
    dynamic_candidate_index.clear();
    dynamic_candidate_index.reserve(task.size());
    dynamic_candidate_positions.assign(task.size(), -1);
    dynamic_candidate_present.assign(task.size(), 0);
    if (!task.empty()) {
        int last = static_cast<int>(task.size()) - 1;
        for (int i = 0; i < last; ++i) {
            if (task[i]->solving.load() != 0) continue;
            dynamic_candidate_positions[i] =
                static_cast<int>(dynamic_candidate_index.size());
            dynamic_candidate_present[i] = 1;
            dynamic_candidate_index.push_back(make_dynamic_candidate_key(i));
        }
        for (int position =
                 static_cast<int>(dynamic_candidate_index.size()) / 2 - 1;
             position >= 0; --position) {
            sift_dynamic_candidate_down(position);
        }
    }
    dynamic_candidate_index_ready = true;
}

void Hydra2CEC::swap_dynamic_candidate_entries(int first, int second) {
    if (first == second) return;
    std::swap(dynamic_candidate_index[first], dynamic_candidate_index[second]);
    dynamic_candidate_positions[dynamic_candidate_index[first].task_id] = first;
    dynamic_candidate_positions[dynamic_candidate_index[second].task_id] = second;
}

void Hydra2CEC::sift_dynamic_candidate_up(int position) {
    while (position > 0) {
        int parent = (position - 1) / 2;
        if (!(dynamic_candidate_index[position] <
              dynamic_candidate_index[parent])) break;
        swap_dynamic_candidate_entries(position, parent);
        position = parent;
    }
}

void Hydra2CEC::sift_dynamic_candidate_down(int position) {
    int size = static_cast<int>(dynamic_candidate_index.size());
    while (true) {
        int left = position * 2 + 1;
        if (left >= size) break;
        int right = left + 1;
        int best = left;
        if (right < size &&
            dynamic_candidate_index[right] < dynamic_candidate_index[left]) {
            best = right;
        }
        if (!(dynamic_candidate_index[best] <
              dynamic_candidate_index[position])) break;
        swap_dynamic_candidate_entries(position, best);
        position = best;
    }
}

void Hydra2CEC::erase_dynamic_candidate(int task_id) {
    if (!dynamic_candidate_index_ready || task_id < 0 ||
        task_id >= static_cast<int>(task.size()) - 1) return;
    if (!dynamic_candidate_present[task_id]) return;
    int position = dynamic_candidate_positions[task_id];
    int last = static_cast<int>(dynamic_candidate_index.size()) - 1;
    swap_dynamic_candidate_entries(position, last);
    dynamic_candidate_index.pop_back();
    dynamic_candidate_present[task_id] = 0;
    dynamic_candidate_positions[task_id] = -1;
    if (position >= static_cast<int>(dynamic_candidate_index.size())) return;

    if (position > 0 &&
        dynamic_candidate_index[position] <
            dynamic_candidate_index[(position - 1) / 2]) {
        sift_dynamic_candidate_up(position);
    } else {
        sift_dynamic_candidate_down(position);
    }
}

void Hydra2CEC::refresh_dynamic_candidate(int task_id) {
    if (!dynamic_candidate_index_ready || task.empty() ||
        task_id < 0) return;
    int last = static_cast<int>(task.size()) - 1;
    if (task_id >= last ||
        task[task_id]->solving.load() != 0 ||
        !dynamic_candidate_present[task_id]) return;

    int position = dynamic_candidate_positions[task_id];
    dynamic_candidate_key old_key = dynamic_candidate_index[position];
    dynamic_candidate_index[position] = make_dynamic_candidate_key(task_id);
    if (dynamic_candidate_index[position] < old_key) {
        sift_dynamic_candidate_up(position);
    } else if (old_key < dynamic_candidate_index[position]) {
        sift_dynamic_candidate_down(position);
    }
}

std::vector<int> Hydra2CEC::collect_dynamic_candidates(int window_size) {
    std::vector<int> candidates;
    if (window_size <= 0 || task.empty()) return candidates;
    if (!dynamic_candidate_index_ready) rebuild_dynamic_candidate_index();

    auto later_candidate = [&](int first, int second) {
        return dynamic_candidate_index[second] <
               dynamic_candidate_index[first];
    };
    std::priority_queue<
        int, std::vector<int>, decltype(later_candidate)> frontier(
            later_candidate);
    if (!dynamic_candidate_index.empty()) frontier.push(0);
    while (!frontier.empty() &&
           static_cast<int>(candidates.size()) < window_size) {
        int position = frontier.top();
        frontier.pop();
        candidates.push_back(dynamic_candidate_index[position].task_id);
        int left = position * 2 + 1;
        int right = left + 1;
        if (left < static_cast<int>(dynamic_candidate_index.size()))
            frontier.push(left);
        if (right < static_cast<int>(dynamic_candidate_index.size()))
            frontier.push(right);
    }

    int last = static_cast<int>(task.size()) - 1;
    if (candidates.empty() && task[last]->solving == 0) candidates.push_back(last);
    return candidates;
}

double Hydra2CEC::dynamic_task_weight(int task_id, double min_cost, double max_cost) {
    double cost_score = 0;
    double cost_range = max_cost - min_cost;
    if (cost_range > 1e-12)
        cost_score = (max_cost - task[task_id]->cost.load()) / cost_range;
    cost_score = std::max(0.0, std::min(1.0, cost_score));
    return std::max(kPriorityFloor, std::pow(cost_score, kSatCostExponent));
}

double Hydra2CEC::dynamic_launch_penalty_factor(int task_id, double min_cost, double max_cost) {
    double cost_norm = 0;
    double cost_range = max_cost - min_cost;
    if (cost_range > 1e-12)
        cost_norm = (task[task_id]->cost.load() - min_cost) / cost_range;
    cost_norm = std::max(0.0, std::min(1.0, cost_norm));
    return 1.0 - cost_norm;
}

int Hydra2CEC::dynamic_task_cap(int task_id) {
    int global_cap = std::min(inner_threads, thread_num);

    int last = static_cast<int>(task.size()) - 1;
    if (task_id == last) {
        return floor_power_of_two(final_task_worker_cap());
    }

    if (task[task_id]->engine == SAT) {
        return floor_power_of_two(global_cap);
    }

    return eps_thread_cap(this, task_id, global_cap);
}

double Hydra2CEC::estimate_sat_literal_count(int task_id) {
    auto* t = task[task_id];
    if (t->estimated_sat_literals > 0) return t->estimated_sat_literals;
    if (t->fanin_cone.empty()) {
        t->estimated_sat_literals = std::max(1.0, 7.0 * std::max(1, t->fanin_size));
        return t->estimated_sat_literals;
    }

    double lits = 0;
    for (int u : t->fanin_cone) {
        if (u <= 0 || u > maxvar) continue;
        int gid = cell[u].gate;
        if (gid <= 0 || gid >= static_cast<int>(gate.size())) continue;
        const auto& gt = gate[gid];
        if (gt.ins == 0 || gt.type == UNUSE) continue;
        if (gt.ins == 1 && t->u != t->v) {
            lits += 4.0;
        } else if (gt.type == Xor) {
            lits += 12.0;
        } else {
            lits += 7.0;
        }
    }

    lits += (t->u != t->v) ? 4.0 : 1.0;
    t->estimated_sat_literals = std::max(1.0, lits);
    return t->estimated_sat_literals;
}

double Hydra2CEC::estimate_eps_chunk_count(int task_id) {
    int extra_len = static_cast<int>(task[task_id]->PI.size()) - maxR;
    if (extra_len <= 0) return 1.0;

    double chunks = 0;
    if (extra_len >= 60) chunks = 1e18;
    else chunks = static_cast<double>(1ULL << extra_len);

    double useful = chunks / static_cast<double>(kEpsCapDivisor);
    return std::max(1.0, useful);
}

double Hydra2CEC::dynamic_work_grain(int task_id, int next_threads) {
    double work = task[task_id]->engine == EPS ?
                  estimate_eps_chunk_count(task_id) :
                  estimate_sat_literal_count(task_id);
    double grain = task[task_id]->engine == EPS ?
                   kEpsGrainChunks :
                   kSatGrainLits;
    return std::min(1.0, work / (grain * next_threads));
}

double Hydra2CEC::dynamic_engine_marginal(int task_id, int current_threads, int next_threads) {
    if (next_threads != (current_threads ? current_threads << 1 : 1)) return 0;

    if (task[task_id]->engine == EPS) {
        return next_threads <= 128 ? 1.0 : 0.0;
    }

    return sat_marginal_value(current_threads, next_threads);
}

std::vector<int> Hydra2CEC::dynamic_allocate_threads(const std::vector<int>& candidates,
                                                     int idle_threads) {
    std::vector<int> allocation(candidates.size(), 0);
    if (candidates.empty() || idle_threads <= 0) return allocation;

    double min_cost = task[candidates[0]]->cost.load();
    double max_cost = min_cost;
    for (int task_id : candidates) {
        min_cost = std::min(min_cost, task[task_id]->cost.load());
        max_cost = std::max(max_cost, task[task_id]->cost.load());
    }

    std::vector<double> weight(candidates.size());
    std::vector<double> launch_penalty(candidates.size());
    for (int i = 0; i < static_cast<int>(candidates.size()); ++i) {
        weight[i] = dynamic_task_weight(candidates[i], min_cost, max_cost);
        launch_penalty[i] = dynamic_launch_penalty_factor(
            candidates[i], min_cost, max_cost);
    }

    int remaining = idle_threads;
    int prefix_len = 0;
    while (remaining > 0) {
        int best = -1;
        int best_next = 0;
        double best_bid = -1;

        int scan_limit = std::min(prefix_len + 1, static_cast<int>(candidates.size()));
        for (int i = 0; i < scan_limit; ++i) {
            int current = allocation[i];
            if (current == 0 && i != prefix_len) continue;
            int next = current ? current << 1 : 1;
            int delta = next - current;
            if (delta > remaining) continue;
            if (next > dynamic_task_cap(candidates[i])) continue;

            double bid = weight[i] *
                         dynamic_engine_marginal(candidates[i], current, next) *
                         dynamic_work_grain(candidates[i], next);
            if (current == 0) bid *= launch_penalty[i];
            if (best == -1 || bid > best_bid) {
                best = i;
                best_next = next;
                best_bid = bid;
            }
        }

        if (best == -1) break;
        remaining -= best_next - allocation[best];
        allocation[best] = best_next;
        if (best == prefix_len && best_next > 0) prefix_len++;
    }
    return allocation;
}

void Hydra2CEC::init_worker(int worker_count) {
    for (int i = 0; i < worker_count; i++) {
        basesolver* w = new basesolver(this);
        worker.push_back(w);
    }
}

void Hydra2CEC::terminate_worker(int worker_count) {
    for (int i = 0; i < worker_count; i++)
        worker[i]->terminate();
}
