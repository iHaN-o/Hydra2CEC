#include "Hydra2CEC.hpp"

bool Hydra2CEC::equivalence_propagate(
    int taskid, std::vector<std::pair<int, int>>& propagated_pairs) {
    bool is_last_task = taskid == static_cast<int>(task.size()) - 1;
    auto* current = task[taskid];
    int u = current->u;
    int v = current->v;
    if (abs(u) <= maxvar && abs(v) <= maxvar && abs(u) != 0 && abs(v) != 0) {
        propagated_pairs.emplace_back(u, v);
        for (auto alias : current->struct_equal) {
            int u1 = alias.first;
            int v1 = alias.second;
            if (abs(u1) > maxvar || abs(v1) > maxvar || abs(u1) == 0 || abs(v1) == 0) continue;
            propagated_pairs.push_back(alias);
        }
    }
    return is_last_task;
}
