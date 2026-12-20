#include "threading.hpp"

#include <algorithm>
#include <cstdlib>
#include <utility>

RunningTask::RunningTask(int task, std::vector<int> assigned_tids)
    : task_id(task),
      tids(std::move(assigned_tids)),
      remaining_workers(static_cast<int>(tids.size())) {
    leader = tids.empty() ? -1 : tids[0];
    for (int tid : tids) {
        if (tid < leader) leader = tid;
    }
}

int RunningTask::leader_tid() const {
    return leader;
}

int RunningTask::thread_count() const {
    std::lock_guard<std::mutex> lock(tids_mtx);
    return static_cast<int>(tids.size());
}

std::vector<int> RunningTask::snapshot_tids() const {
    std::lock_guard<std::mutex> lock(tids_mtx);
    return tids;
}

bool RunningTask::has_sat_base_node(int node) const {
    node = std::abs(node);
    return std::binary_search(sat_base_nodes.begin(), sat_base_nodes.end(), node);
}

int RunningTask::map_sat_literal(int lit) {
    if (!lit) return 0;
    int node = std::abs(lit);
    auto pos = std::lower_bound(sat_base_nodes.begin(), sat_base_nodes.end(), node);
    int local = 0;
    if (pos != sat_base_nodes.end() && *pos == node) {
        local = static_cast<int>(pos - sat_base_nodes.begin()) + 1;
    } else {
        std::lock_guard<std::mutex> lock(sat_mapping_mtx);
        auto [it, inserted] = sat_extra_nodes.emplace(node, 0);
        if (inserted) {
            it->second = static_cast<int>(sat_base_nodes.size() + sat_extra_nodes.size());
        }
        local = it->second;
    }
    return lit < 0 ? -local : local;
}
