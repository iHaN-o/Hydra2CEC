#ifndef HYDRA2CEC_HPP_INCLUDED
#define HYDRA2CEC_HPP_INCLUDED
#include <cassert>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdio>
#include <deque>
#include <list>
#include <memory>
#include <mutex>
#include <shared_mutex>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "utils/bitset.h"
#include "threading.hpp"

extern "C" {
    #include "src/kissat.h"
}

struct Hydra2CEC;
struct aiger;
enum gate_type {And, Xor, UNUSE};
enum solving_engine {NONE, SAT, EPS};

struct pending_sat_lemma_batch {
    std::vector<std::pair<int, int>> pairs;
    std::vector<std::pair<int, int>> targets;
};

struct type_gate {
    int in[2] = {0, 0};
    int out = 0;
    unsigned char ins = 0;
    unsigned char type = And;
    void push_in(int x) {
        assert(ins < 2);
        in[ins++] = x;
    }
    int       &operator [] (int index)       { return in[index]; }
    const int& operator [] (int index) const { return in[index]; }
};

struct type_cell {
    int fanouts = 0;
    int gate = 0;
};

struct eps_operation {
    int output_slot;
    int lhs_slot;
    int rhs_slot;
    int output_lit;
    int lhs_lit;
    int rhs_lit;
    unsigned char type;
};

struct verify_task {
    int u;
    int v;
    int engine = NONE;
    std::vector<std::pair<int, int>> struct_equal;
    std::atomic<int> solving{0}; // 0: not started, 1: running, 2: finished
    std::unordered_map<int, int> fanin_task;
    std::vector<int> PI;
    std::vector<int> forward_task, backward_task;
    std::vector<double> forward_weight, backward_weight;
    std::vector<int> fanin_cone;
    std::vector<int> eps_eval_gates;
    std::vector<eps_operation> eps_operations;
    int eps_slot_count = 0;
    int eps_u_slot = -1;
    int eps_v_slot = -1;
    std::atomic<double> cost{0};
    std::atomic<double> benefit{0};
    int fanin_size = 0;
    double estimated_sat_literals = 0;
    std::atomic<int> result{-1};

    verify_task(int x, int y) : u(x), v(y) {}
};

struct verified_pair {
private:
    std::vector<std::pair<int, int>> vp;
    mutable std::shared_mutex mtx;
public:
    void push_batch(const std::vector<std::pair<int, int>>& pairs) {
        if (pairs.empty()) return;
        std::unique_lock lock(mtx);
        vp.insert(vp.end(), pairs.begin(), pairs.end());
    }

    std::vector<std::pair<int, int>> snapshot(size_t begin = 0) const {
        std::shared_lock lock(mtx);
        if (begin >= vp.size()) return {};
        auto first = vp.begin() + static_cast<std::ptrdiff_t>(begin);
        return {first, vp.end()};
    }

};

struct dynamic_candidate_key {
    double cost;
    int engine_order;
    long long pi_order;
    double benefit_order;
    int task_id;

    bool operator<(const dynamic_candidate_key& other) const {
        return std::tie(cost, engine_order, pi_order, benefit_order, task_id) <
               std::tie(other.cost, other.engine_order, other.pi_order,
                        other.benefit_order, other.task_id);
    }
};

struct basesolver {
    std::atomic<int> solving_state; // 1: SAT solving 0: not
    std::atomic<int> solving_engine; // SAT: 0, EPS: 1, not solving: -1
    std::atomic<int> need_terminated; // To stop EPCEC
    kissat * ksolver;
    Hydra2CEC *controller;
    void terminate();
    void SAT_solver_init();
    explicit basesolver(Hydra2CEC* s);
};


struct Hydra2CEC {
    static constexpr int kMinBatchCores = 32;
    static constexpr double kMaxBatchWaitMs = 20.0;
    static constexpr double kSatCostExponent = 1.25;
    static constexpr double kPriorityFloor = 0.1;
    static constexpr double kSatGrainLits = 1000.0;
    static constexpr double kEpsGrainChunks = 128.0;
    int thread_num = 1;
    int ignore_size = 0;
    FILE* file;
    int maxvar, output, inputs, rounds = 18;
    int *input, *topo_index, *used, *size, *is_input, *topo_counter;
    std::vector<type_gate> gate;
    type_cell *cell;
    std::vector<int> fanout_offsets, fanout_gates;
    std::vector<int> *epcec_in, *epcec_out;
    int maxR = 14;
    int sat_share_lits = 1500;
    int sat_share_intv_ms = 500;
    int sat_filter_lbd = 1;
    int sat_lbd_limit = 2;
    int eps_limit = 36;
    int eps_limit_from_cli = 0;
    int ignore_size_from_cli = 0;
    int *local_stamp;
    int **used_var;
    int *par;
    int **queue;
    int *xors_bot;
    int *bucket;
    std::vector<int> *node2task;
    std::vector<std::pair<int, std::pair<int, int>>> equal_pairs;
    std::vector<verify_task*> task;
    std::vector<basesolver*> worker;
    verified_pair verified_pairs;
    aiger *aig;
    int *use1, *use2, *q1, *q2;
    std::mutex sat_solver_mutex;
    BitsetPool global_pool;
    int inner_threads = 1;
    int final_result = -1;
    std::atomic<int> global_terminate{0};
    int dynamic_idle_waiting = 0;
    std::chrono::steady_clock::time_point dynamic_idle_since;
    std::vector<ThreadLocalData> thread_data;
    std::deque<int> idle_cores;
    std::list<RunningTask> running_tasks;
    std::vector<std::unique_ptr<PersistentWorker>> persistent_workers;
    std::vector<std::thread> persistent_threads;
    std::mutex scheduler_event_mtx;
    std::condition_variable scheduler_event_cv;
    std::atomic<unsigned long long> scheduler_event_epoch{0};
    std::vector<dynamic_candidate_key> dynamic_candidate_index;
    std::vector<int> dynamic_candidate_positions;
    std::vector<unsigned char> dynamic_candidate_present;
    std::vector<unsigned int> dynamic_candidate_change_marks;
    unsigned int dynamic_candidate_change_generation = 0;
    std::vector<int> dynamic_changed_candidates_scratch;
    bool dynamic_candidate_index_ready = false;
    std::vector<pending_sat_lemma_batch> pending_sat_lemma_batches;

    int  find_par(int x);
    void cal_size();
    void cal_topo_index();
    void identify();
    void recalculate_outs();
    bool match_xor(int x);

    int  sign(int x);
    void aiger_preprocess();
    bool logic_simulation();
    int  run_eps(int thread_id, int task_id);
    bool simulate_eps_group(Bitset** result, int len_size, int thread_id,
                            int task_id,
                            std::atomic<int>* stop = nullptr);
    bool simulate_parallel_eps_plan(std::vector<Bitset*>& values, int task_id,
                                    std::atomic<int>* stop = nullptr);
    bool compare_task_structures(int u1, int v1, int u2, int v2);
    bool miter_verification(int id);
    void init_worker(int worker_count);
    void terminate_worker(int worker_count);
    void initialize_task_pool();
    void build_tbg();
    void release_preprocessing_workspace();
    std::vector<int> collect_dynamic_candidates(int window_size);
    dynamic_candidate_key make_dynamic_candidate_key(int task_id) const;
    void rebuild_dynamic_candidate_index();
    void erase_dynamic_candidate(int task_id);
    void refresh_dynamic_candidate(int task_id);
    void swap_dynamic_candidate_entries(int first, int second);
    void sift_dynamic_candidate_up(int position);
    void sift_dynamic_candidate_down(int position);
    double dynamic_task_weight(int task_id, double min_cost, double max_cost);
    double dynamic_launch_penalty_factor(int task_id, double min_cost, double max_cost);
    int  final_task_worker_cap() const;
    int  dynamic_task_cap(int task_id);
    double estimate_sat_literal_count(int task_id);
    double estimate_eps_chunk_count(int task_id);
    double dynamic_work_grain(int task_id, int next_threads);
    double dynamic_engine_marginal(int task_id, int current_threads, int next_threads);
    std::vector<int> dynamic_allocate_threads(const std::vector<int>& candidates, int idle_threads);
    bool should_wait_dynamic_batch();
    int  launch_dynamic_batch();
    int  expand_running_final_task();
    void determine_task_engine();
    void init_parallel_sat_threads();
    void initialize_sat_sharing(RunningTask& rt);
    void prepare_sat_encoding(RunningTask& rt);
    int  encode_sat_task(RunningTask& rt, std::vector<int>& cnf);
    int  solve_sat_cnf(int thread_id, int local_rank, RunningTask& rt);
    void terminate_task_solvers(const RunningTask& rt);
    void resize_parallel_sat_task(RunningTask& rt, int threads);
    void stage_verified_pairs_for_running_sat(
        const std::vector<std::pair<int, int>>& pairs);
    void flush_verified_pairs_to_running_sat();
    int  solve_parallel_eps_worker(int thread_id, RunningTask& rt);
    bool equivalence_propagate(
        int taskid, std::vector<std::pair<int, int>>& propagated_pairs);
    void init_fixed_scheduler();
    std::vector<int> acquire_cores(int count = -1);
    RunningTask& add_running_task(int task_id, std::vector<int> tids);
    void release_cores(const std::vector<int>& tids);
    void start_persistent_workers();
    void stop_persistent_workers();
    void persistent_worker_loop(int thread_id);
    void assign_persistent_worker(int thread_id, RunningTask& task, int local_rank);
    void launch_task(RunningTask& task);
    void wait_for_scheduler_event(
        unsigned long long observed,
        std::chrono::steady_clock::time_point deadline =
            std::chrono::steady_clock::time_point::max());
    void erase_done_tasks();
    int  fixed_two_level_sweeping();
    int  solve_fixed();
};

Hydra2CEC* Hydra2CEC_init(int argc, char* argv[]);

#endif
