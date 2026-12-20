#include "Hydra2CEC.hpp"
#include "utils/paras.hpp"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <omp.h>

extern "C" {
    #include "utils/aiger.h"
}

namespace {

struct IntParameter {
    const char* name;
    int Hydra2CEC::*value;
    int low;
    int high;
    const char* comment;
};

const IntParameter int_parameters[] = {
    {"thread_num", &Hydra2CEC::thread_num, 1, 1024, "number of persistent workers"},
    {"inner_threads", &Hydra2CEC::inner_threads, 1, 1024, "non-final task worker cap"},
    {"sat_share_lits", &Hydra2CEC::sat_share_lits, 0, INT_MAX, "SAT clause sharing literal budget"},
    {"sat_share_intv_ms", &Hydra2CEC::sat_share_intv_ms, 0, INT_MAX, "SAT clause sharing interval in milliseconds"},
    {"sat_filter_lbd", &Hydra2CEC::sat_filter_lbd, 0, 1, "filter shared SAT clauses by LBD"},
    {"sat_lbd_limit", &Hydra2CEC::sat_lbd_limit, 0, INT_MAX, "initial SAT clause sharing LBD limit"},
    {"eps_limit", &Hydra2CEC::eps_limit, 0, INT_MAX, "maximum PI count considered for EPS"},
    {"maxR", &Hydra2CEC::maxR, 1, 30, "EPS bit-parallel input width"},
    {"rounds", &Hydra2CEC::rounds, 1, 30, "logic simulation rounds"},
    {"ignore_size", &Hydra2CEC::ignore_size, 0, INT_MAX, "ignore candidate pairs below this total size"},
};

const IntParameter* find_int_parameter(const std::string& name) {
    for (const auto& parameter : int_parameters) {
        if (name == parameter.name) return &parameter;
    }
    return nullptr;
}

bool parse_int(const char* text, int& value) {
    errno = 0;
    char* end = nullptr;
    long parsed = std::strtol(text, &end, 10);
    if (errno || end == text || *end != '\0' || parsed < INT_MIN || parsed > INT_MAX) return false;
    value = static_cast<int>(parsed);
    return true;
}

}

void print_hydra2cec_usage(const char* program, const Hydra2CEC* S) {
    fprintf(stderr, "Usage: %s <input_file> [--name=value ...]\n", program);
    fprintf(stderr, "Options also accept '--name value'.\n\n");
    for (const auto& parameter : int_parameters) {
        fprintf(stderr, "  --%-27s current=%-6d range=[%d,%d]  %s\n",
                parameter.name, S->*(parameter.value), parameter.low, parameter.high,
                parameter.comment);
    }
}

int parse_hydra2cec_parameters(Hydra2CEC* S, int argc, char* argv[], int start) {
    for (int i = start; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            print_hydra2cec_usage(argv[0], S);
            return 0;
        }
        if (arg.rfind("--", 0) != 0) {
            fprintf(stderr, "Unknown positional argument: %s\n", argv[i]);
            return -1;
        }

        size_t equal = arg.find('=');
        std::string name = arg.substr(2, equal == std::string::npos ? equal : equal - 2);
        const IntParameter* int_parameter = find_int_parameter(name);
        if (!int_parameter) {
            fprintf(stderr, "Unknown parameter: --%s\n", name.c_str());
            return -1;
        }

        const char* text = nullptr;
        if (equal != std::string::npos) {
            text = argv[i] + equal + 1;
        } else {
            if (i + 1 >= argc) {
                fprintf(stderr, "Missing value for --%s\n", name.c_str());
                return -1;
            }
            text = argv[++i];
        }

        int value = 0;
        if (!parse_int(text, value) || value < int_parameter->low || value > int_parameter->high) {
            fprintf(stderr, "Invalid value for --%s: %s (expected [%d,%d])\n",
                    name.c_str(), text, int_parameter->low, int_parameter->high);
            return -1;
        }
        S->*(int_parameter->value) = value;
        if (name == "eps_limit") S->eps_limit_from_cli = 1;
        if (name == "ignore_size") S->ignore_size_from_cli = 1;
    }
    return 1;
}

void Hydra2CEC::init_fixed_scheduler() {
    global_terminate.store(0);
    dynamic_idle_waiting = 0;
    scheduler_event_epoch.store(0, std::memory_order_relaxed);
    dynamic_candidate_index_ready = false;
    dynamic_candidate_change_marks.assign(task.size(), 0);
    dynamic_candidate_change_generation = 0;
    dynamic_changed_candidates_scratch.clear();
    pending_sat_lemma_batches.clear();
    idle_cores.clear();
    running_tasks.clear();
    thread_data.resize(thread_num);

    for (int i = 0; i < thread_num; ++i) {
        idle_cores.push_back(i);
    }
    rebuild_dynamic_candidate_index();
    init_parallel_sat_threads();
}

std::vector<int> Hydra2CEC::acquire_cores(int count) {
    if (count < 0) {
        count = inner_threads;
        if (count > thread_num) count = thread_num;
        if (count < 1) count = 1;
    }
    if (static_cast<int>(idle_cores.size()) < count) return {};

    std::vector<int> tids;
    tids.reserve(count);
    while (static_cast<int>(tids.size()) < count) {
        int tid = idle_cores.front();
        idle_cores.pop_front();
        tids.push_back(tid);
    }
    return tids;
}

RunningTask& Hydra2CEC::add_running_task(int task_id, std::vector<int> tids) {
    running_tasks.emplace_back(task_id, std::move(tids));
    return running_tasks.back();
}

void Hydra2CEC::release_cores(const std::vector<int>& tids) {
    for (int tid : tids) {
        idle_cores.push_back(tid);
    }
}

void Hydra2CEC::start_persistent_workers() {
    persistent_workers.resize(thread_num);
    persistent_threads.reserve(thread_num);
    for (int i = 0; i < thread_num; ++i) {
        if (!persistent_workers[i]) persistent_workers[i] = std::make_unique<PersistentWorker>();
        persistent_workers[i]->terminate = 0;
        persistent_workers[i]->task = nullptr;
        persistent_threads.emplace_back(&Hydra2CEC::persistent_worker_loop, this, i);
    }
}

void Hydra2CEC::stop_persistent_workers() {
    for (auto& slot : persistent_workers) {
        if (!slot) continue;
        {
            std::lock_guard<std::mutex> lock(slot->mtx);
            slot->terminate = 1;
        }
        slot->cv.notify_one();
    }
    for (auto& th : persistent_threads) {
        if (th.joinable()) th.join();
    }
    persistent_threads.clear();
}

void Hydra2CEC::assign_persistent_worker(int thread_id, RunningTask& rt, int local_rank) {
    auto& slot = persistent_workers[thread_id];
    {
        std::lock_guard<std::mutex> lock(slot->mtx);
        slot->task = &rt;
        slot->local_rank = local_rank;
    }
    slot->cv.notify_one();
}

void Hydra2CEC::persistent_worker_loop(int tid) {
    auto& slot = persistent_workers[tid];
    while (true) {
        RunningTask* rt = nullptr;
        int rank = 0;
        {
            std::unique_lock<std::mutex> lock(slot->mtx);
            slot->cv.wait(lock, [&] { return slot->terminate || slot->task != nullptr; });
            if (slot->terminate) break;
            rt = slot->task;
            rank = slot->local_rank;
            slot->task = nullptr;
        }

        int leader = rt->leader_tid();
        bool parallel_eps = task[rt->task_id]->engine == EPS && static_cast<int>(task[rt->task_id]->PI.size()) >= maxR;
        if (task[rt->task_id]->engine == SAT) {
            if (tid == leader) {
                prepare_sat_encoding(*rt);
                rt->encoded_verified_pairs = encode_sat_task(*rt, rt->cnf);
                {
                    std::lock_guard<std::mutex> lock(rt->cnf_mtx);
                    rt->cnf_ready.store(1, std::memory_order_release);
                }
                rt->cnf_cv.notify_all();
            } else {
                std::unique_lock<std::mutex> lock(rt->cnf_mtx);
                rt->cnf_cv.wait(lock, [&] {
                    return rt->cnf_ready.load(std::memory_order_acquire);
                });
            }
            if (rt->cnf_ready.load(std::memory_order_acquire) && !global_terminate.load()) {
                solve_sat_cnf(tid, rank, *rt);
            }
        } else if (parallel_eps) {
            int eq = solve_parallel_eps_worker(tid, *rt);
            if (eq == 0) {
                int old = -1;
                rt->result.compare_exchange_strong(old, 0);
                rt->stop.store(1);
            }
        } else if (tid == leader && !global_terminate.load()) {
            auto* current = task[rt->task_id];
            epcec_in[tid] = current->PI;
            epcec_out[tid] = {current->u, current->v};
            worker[tid]->solving_engine = 1;
            int eq = run_eps(tid, rt->task_id);
            rt->result.store(eq);
            rt->stop.store(1);
        }

        if (rt->remaining_workers.fetch_sub(1) == 1) {
            if (parallel_eps && !global_terminate.load() && rt->result.load() == -1) {
                rt->result.store(1);
            }
            rt->state.store(0, std::memory_order_release);
            scheduler_event_epoch.fetch_add(1, std::memory_order_release);
            scheduler_event_cv.notify_one();
        }
    }
}

void Hydra2CEC::wait_for_scheduler_event(
    unsigned long long observed,
    std::chrono::steady_clock::time_point deadline) {
    std::unique_lock<std::mutex> lock(scheduler_event_mtx);
    auto event_arrived = [&] {
        return scheduler_event_epoch.load(std::memory_order_acquire) != observed;
    };
    if (deadline == std::chrono::steady_clock::time_point::max()) {
        scheduler_event_cv.wait(lock, event_arrived);
    } else {
        scheduler_event_cv.wait_until(lock, deadline, event_arrived);
    }
}

void Hydra2CEC::launch_task(RunningTask& rt) {
    if (task[rt.task_id]->engine == SAT) initialize_sat_sharing(rt);
    std::vector<int> tids = rt.snapshot_tids();
    for (int rank = 0; rank < static_cast<int>(tids.size()); ++rank) {
        assign_persistent_worker(tids[rank], rt, rank);
    }
}

int Hydra2CEC::launch_dynamic_batch() {
    int idle_threads = static_cast<int>(idle_cores.size());
    int window_size = idle_threads;
    std::vector<int> candidates = collect_dynamic_candidates(window_size);
    if (candidates.empty()) return -1;

    std::vector<int> allocation = dynamic_allocate_threads(candidates, idle_threads);
    int launched = 0;
    for (int i = 0; i < static_cast<int>(candidates.size()); ++i) {
        if (!allocation[i]) continue;
        int task_id = candidates[i];
        erase_dynamic_candidate(task_id);
        task[task_id]->solving = 1;
        std::vector<int> tids = acquire_cores(allocation[i]);
        RunningTask& rt = add_running_task(task_id, std::move(tids));
        launch_task(rt);
        launched++;
    }
    return launched;
}

int Hydra2CEC::final_task_worker_cap() const {
    if (aig->num_ands >= 1'000'000) return std::min(thread_num, 80);
    return thread_num;
}

int Hydra2CEC::expand_running_final_task() {
    if (task.empty() || idle_cores.empty()) return 0;
    int final_task = static_cast<int>(task.size()) - 1;
    if (task[final_task]->solving.load() != 1) return 0;

    for (auto& rt : running_tasks) {
        if (rt.task_id != final_task || rt.state.load() != 1 || rt.result.load() != -1) continue;

        int available = static_cast<int>(idle_cores.size());
        const int cap = final_task_worker_cap();
        if (cap < thread_num) {
            available = std::min(available, cap - rt.thread_count());
            if (available <= 0) return 0;
        }
        std::vector<int> tids = acquire_cores(available);
        if (tids.empty()) return 0;

        int added = static_cast<int>(tids.size());
        int old_remaining = rt.remaining_workers.fetch_add(added);
        if (old_remaining <= 0 || rt.state.load() != 1 || rt.result.load() != -1 || global_terminate.load()) {
            rt.remaining_workers.fetch_sub(added);
            release_cores(tids);
            return 0;
        }

        std::vector<int> ranks;
        ranks.reserve(tids.size());
        int total_threads = 0;
        {
            std::lock_guard<std::mutex> lock(rt.tids_mtx);
            int start_rank = static_cast<int>(rt.tids.size());
            for (int tid : tids) {
                ranks.push_back(start_rank++);
                rt.tids.push_back(tid);
            }
            total_threads = static_cast<int>(rt.tids.size());
        }
        resize_parallel_sat_task(rt, total_threads);

        for (int i = 0; i < static_cast<int>(tids.size()); ++i) {
            assign_persistent_worker(tids[i], rt, ranks[i]);
        }
        return 1;
    }
    return 0;
}

bool Hydra2CEC::should_wait_dynamic_batch() {
    if (idle_cores.empty() || running_tasks.empty()) {
        dynamic_idle_waiting = 0;
        return false;
    }

    int min_batch = std::min(kMinBatchCores, thread_num);
    if (static_cast<int>(idle_cores.size()) >= min_batch) {
        dynamic_idle_waiting = 0;
        return false;
    }

    auto now = std::chrono::steady_clock::now();
    if (!dynamic_idle_waiting) {
        dynamic_idle_waiting = 1;
        dynamic_idle_since = now;
        return true;
    }

    double waited_ms = std::chrono::duration<double, std::milli>(
        now - dynamic_idle_since).count();
    if (waited_ms < kMaxBatchWaitMs) return true;

    dynamic_idle_waiting = 0;
    return false;
}

void Hydra2CEC::erase_done_tasks() {
    std::vector<std::list<RunningTask>::iterator> finished_tasks;
    for (auto it = running_tasks.begin(); it != running_tasks.end(); ++it) {
        if (it->state.load() == 0) finished_tasks.push_back(it);
    }
    if (finished_tasks.empty()) return;

    if (++dynamic_candidate_change_generation == 0) {
        std::fill(dynamic_candidate_change_marks.begin(),
                  dynamic_candidate_change_marks.end(), 0);
        dynamic_candidate_change_generation = 1;
    }
    auto& changed_candidates = dynamic_changed_candidates_scratch;
    changed_candidates.clear();
    for (auto it : finished_tasks) {
        auto* current = task[it->task_id];
        auto collect_changed = [&](int changed) {
            if (dynamic_candidate_change_marks[changed] ==
                dynamic_candidate_change_generation) return;
            dynamic_candidate_change_marks[changed] =
                dynamic_candidate_change_generation;
            changed_candidates.push_back(changed);
        };
        for (int changed : current->forward_task) collect_changed(changed);
        for (int changed : current->backward_task) collect_changed(changed);
    }
    std::vector<std::pair<int, int>> propagated_pairs;
    for (auto it : finished_tasks) {
        int taskid = it->task_id;
        int eq = it->result.load();
        bool is_final_task = (taskid == static_cast<int>(task.size()) - 1);
        if (!is_final_task || eq != -1) {
            task[taskid]->solving = 2;
            task[taskid]->result = eq;
        }

        for (int i = 0; i < task[taskid]->forward_task.size(); ++i) {
            int preid = task[taskid]->forward_task[i];
            double benefit = task[preid]->benefit.load() - task[taskid]->forward_weight[i];
            task[preid]->benefit.store(std::max(0.0, benefit));
        }
        for (int i = 0; i < task[taskid]->backward_task.size(); ++i) {
            int sufid = task[taskid]->backward_task[i];
            double cost = task[sufid]->cost.load() - task[taskid]->backward_weight[i];
            task[sufid]->cost.store(std::max(0.0, cost));
        }

        if (is_final_task && eq != -1) {
            final_result = eq;
            global_terminate.store(1);
            terminate_worker(thread_num);
        } else if (eq == 1 && equivalence_propagate(taskid, propagated_pairs)) {
            final_result = eq;
            global_terminate.store(1);
            terminate_worker(thread_num);
        }

        std::vector<int> tids = it->snapshot_tids();
        for (int tid : tids) {
            worker[tid]->solving_engine = -1;
        }
        release_cores(tids);
    }
    for (int changed : changed_candidates) {
        refresh_dynamic_candidate(changed);
    }
    for (auto it : finished_tasks) running_tasks.erase(it);

    verified_pairs.push_batch(propagated_pairs);
    if (!global_terminate.load()) {
        stage_verified_pairs_for_running_sat(propagated_pairs);
    }
}

void Hydra2CEC::release_preprocessing_workspace() {
    for (int i = 0; i < thread_num; ++i) {
        delete[] queue[i];
        delete[] used_var[i];
    }
    delete[] queue;
    delete[] used_var;
    queue = nullptr;
    used_var = nullptr;

    delete[] local_stamp;
    delete[] node2task;
    delete[] use1;
    delete[] use2;
    delete[] q1;
    delete[] q2;
    delete[] par;
    delete[] xors_bot;
    delete[] bucket;
    delete[] used;
    delete[] is_input;
    delete[] topo_counter;
    delete[] size;
    delete[] input;
    delete[] topo_index;

    local_stamp = nullptr;
    node2task = nullptr;
    use1 = use2 = q1 = q2 = nullptr;
    par = xors_bot = bucket = nullptr;
    used = is_input = topo_counter = size = input = topo_index = nullptr;

    std::vector<int>().swap(fanout_offsets);
    std::vector<int>().swap(fanout_gates);
    std::vector<std::pair<int, std::pair<int, int>>>().swap(equal_pairs);
    for (auto* current : task) {
        current->fanin_task.clear();
        current->fanin_task.rehash(0);
    }
}

int Hydra2CEC::fixed_two_level_sweeping() {
    final_result = -1;
    init_worker(thread_num);
    initialize_task_pool();
    determine_task_engine();
    bool has_parallel_eps = std::any_of(task.begin(), task.end(), [&](verify_task* current) {
        return current->engine == EPS && static_cast<int>(current->PI.size()) >= maxR;
    });
    if (has_parallel_eps) global_pool.init(1 << maxR, maxvar / 10);
    #pragma omp parallel for schedule(static, 1)
    for (int id = 0; id < thread_num; ++id) {
        memset(used_var[id], 0, sizeof(int) * (maxvar + 1));
        local_stamp[id] = 0;
    }
    build_tbg();
    release_preprocessing_workspace();
    init_fixed_scheduler();
    start_persistent_workers();

    int no_more_tasks = 0;
    unsigned long long processed_epoch =
        scheduler_event_epoch.load(std::memory_order_acquire);
    while (!running_tasks.empty() || (!global_terminate.load() && !no_more_tasks)) {
        unsigned long long current_epoch =
            scheduler_event_epoch.load(std::memory_order_acquire);
        if (current_epoch != processed_epoch) {
            erase_done_tasks();
            processed_epoch = current_epoch;
        }

        if (!global_terminate.load() && !idle_cores.empty()) {
            if (should_wait_dynamic_batch()) {
                flush_verified_pairs_to_running_sat();
                auto deadline = dynamic_idle_since +
                    std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                        std::chrono::duration<double, std::milli>(kMaxBatchWaitMs));
                wait_for_scheduler_event(processed_epoch, deadline);
                continue;
            }
            int launched = launch_dynamic_batch();
            if (launched == -1) launched = expand_running_final_task();
            if (launched <= 0) {
                no_more_tasks = 1;
            } else if (!idle_cores.empty()) {
                flush_verified_pairs_to_running_sat();
                continue;
            }
        }

        flush_verified_pairs_to_running_sat();
        if (!running_tasks.empty()) {
            wait_for_scheduler_event(processed_epoch);
        }
    }

    erase_done_tasks();
    flush_verified_pairs_to_running_sat();
    stop_persistent_workers();
    return final_result;
}

int Hydra2CEC::solve_fixed() {
    omp_set_num_threads(thread_num);
    aiger_preprocess();
    identify();
    cal_topo_index();
    cal_size();

    if (inputs <= 5) {
        init_worker(1);
        return miter_verification(0);
    }

    bool simulation_result = logic_simulation();
    if (!simulation_result) return 0;
    return fixed_two_level_sweeping();
}

Hydra2CEC* Hydra2CEC_init(int argc, char* argv[]) {
    auto* S = new Hydra2CEC();
    if (argc < 2 || !strcmp(argv[1], "--help") || !strcmp(argv[1], "-h")) {
        print_hydra2cec_usage(argv[0], S);
        exit(argc < 2 ? -1 : 0);
    }

    int parsed = parse_hydra2cec_parameters(S, argc, argv, 2);
    if (parsed <= 0) {
        if (parsed < 0) print_hydra2cec_usage(argv[0], S);
        exit(parsed < 0 ? -1 : 0);
    }

    S->aig = aiger_init();
    S->file = fopen(argv[1], "r");
    if (!S->file) {
        fprintf(stderr, "Cannot open input file: %s\n", argv[1]);
        exit(-1);
    }
    return S;
}
