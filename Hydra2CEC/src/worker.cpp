#include "Hydra2CEC.hpp"

#include <queue>

bool Hydra2CEC::compare_task_structures(int u1, int v1, int u2, int v2) {
    // Both cones must use the same bijection, including their shared inputs.
    int count = 0;
    auto compatible = [&](int a, int b) {
        if (!a || !b) return a == b;
        if ((a < 0) != (b < 0)) return false;
        int x = abs(a), y = abs(b);
        return size[x] == size[y] && (!use1[x] || use1[x] == y) &&
               (!use2[y] || use2[y] == x);
    };

    auto add_pair = [&](int a, int b) {
        if (!compatible(a, b)) return false;
        int x = abs(a), y = abs(b);
        if (x && !use1[x]) {
            use1[x] = y;
            use2[y] = x;
            q1[count] = x;
            q2[count++] = y;
        }
        return true;
    };

    bool equal = add_pair(u1, u2) && add_pair(v1, v2);
    for (int i = 0; equal && i < count; ++i) {
        const auto& first = gate[cell[q1[i]].gate];
        const auto& second = gate[cell[q2[i]].gate];
        if (first.ins != second.ins || first.type != second.type) {
            equal = false;
            break;
        }
        if (first.ins == 0) continue;

        int a = first[0], b = first[1];
        int c = second[0], d = second[1];
        if (!compatible(a, c) || !compatible(b, d)) std::swap(c, d);
        equal = add_pair(a, c) && add_pair(b, d);
    }
    for (int i = 0; i < count; ++i) {
        use1[q1[i]] = 0;
        use2[q2[i]] = 0;
    }
    return equal;
}

bool Hydra2CEC::miter_verification(int id) {
    worker[id]->SAT_solver_init();
    kissat* ksolver = worker[id]->ksolver;
    worker[id]->solving_engine = 0;
    int stamp = ++local_stamp[id];
    std::queue<int> q;
    int o = output >> 1;
    q.push(o), used_var[id][o] = stamp;
    while (!q.empty()) {
        int u = q.front();
        q.pop();
        auto& gt = gate[cell[u].gate];
        if (gt.ins == 0) continue;
        assert(gt.ins == 2);
        int a = gt[0], b = gt[1];
        if (gt.type == And) {
            kissat_add(ksolver, -u); kissat_add(ksolver, a); kissat_add(ksolver, 0);
            kissat_add(ksolver, -u); kissat_add(ksolver, b); kissat_add(ksolver, 0);
            kissat_add(ksolver, -a); kissat_add(ksolver, -b); kissat_add(ksolver, u); kissat_add(ksolver, 0);
        } 
        else {
            assert(gt.type == Xor);
            kissat_add(ksolver, -a); kissat_add(ksolver, -b); kissat_add(ksolver, -u); kissat_add(ksolver, 0);
            kissat_add(ksolver, -a); kissat_add(ksolver, b); kissat_add(ksolver, u); kissat_add(ksolver, 0);
            kissat_add(ksolver, a); kissat_add(ksolver, -b); kissat_add(ksolver, u); kissat_add(ksolver, 0);
            kissat_add(ksolver, a); kissat_add(ksolver, b); kissat_add(ksolver, -u); kissat_add(ksolver, 0);
        }
        a = abs(a), b = abs(b);
        if (used_var[id][a] != stamp) q.push(a), used_var[id][a] = stamp;
        if (used_var[id][b] != stamp) q.push(b), used_var[id][b] = stamp;
    }    
    for (auto [x, y] : verified_pairs.snapshot()) {
        kissat_add(ksolver, -x); kissat_add(ksolver, y); kissat_add(ksolver, 0);
        kissat_add(ksolver, x); kissat_add(ksolver, -y); kissat_add(ksolver, 0);
    }
    if (output & 1) {
        kissat_add(ksolver, -o); kissat_add(ksolver, 0);
    } 
    else {
        kissat_add(ksolver, o); kissat_add(ksolver, 0);
    }
    int result = kissat_solve(ksolver);  
    kissat_release(ksolver);
    {
        std::lock_guard<std::mutex> lock(sat_solver_mutex);
        worker[id]->ksolver = nullptr;
    }
    return result == 20;
}
