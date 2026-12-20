#ifndef HYDRA2CEC_THREADING_HPP
#define HYDRA2CEC_THREADING_HPP

#include <atomic>
#include <condition_variable>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <vector>

struct SatSharing;
struct SatSolverState;
class Bitset;

struct ThreadLocalData {
    std::shared_ptr<SatSolverState> sat_state;
    std::vector<Bitset*> eps_slots;
};

struct RunningTask {
    int task_id = -1;
    int leader = -1;
    std::vector<int> tids;
    mutable std::mutex tids_mtx;

    std::atomic<int> state{1}; // 1 running, 0 done
    std::atomic<int> remaining_workers{0};
    std::atomic<int> stop{0};
    std::atomic<int> result{-1};
    std::atomic<int> cnf_ready{0};
    std::mutex cnf_mtx;
    std::condition_variable cnf_cv;
    std::atomic<unsigned long long> eps_next_extra{0};
    int encoded_verified_pairs = 0;
    std::vector<int> cnf;
    std::shared_ptr<SatSharing> sat_sharing;
    std::vector<int> sat_base_nodes;
    std::unordered_map<int, int> sat_extra_nodes;
    std::mutex sat_mapping_mtx;
    // The reduced final CNF and its original-to-reduced literal map are published together.
    std::vector<int> reduced_sat_literals;
    RunningTask(int task, std::vector<int> assigned_tids);
    int leader_tid() const;
    int thread_count() const;
    std::vector<int> snapshot_tids() const;
    bool has_sat_base_node(int node) const;
    int map_sat_literal(int lit);
};

struct PersistentWorker {
    int local_rank = 0;
    int terminate = 0;
    RunningTask* task = nullptr;
    std::mutex mtx;
    std::condition_variable cv;
};

#endif
