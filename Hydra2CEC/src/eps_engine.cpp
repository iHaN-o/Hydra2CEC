#include "Hydra2CEC.hpp"
#include "utils/bitset.h"

#include <algorithm>

namespace {

void delete_local_eps_result(Bitset** local_result, const std::vector<int>& fanin_cone) {
    for (int u : fanin_cone) {
        delete local_result[u];
        local_result[u] = nullptr;
    }
    delete[] local_result;
}

}

bool Hydra2CEC::simulate_eps_group(Bitset** result, int len_size, int id,
                                   int task_id,
                                   std::atomic<int>* stop) {
    int stop_check = 0;
    for (int c : task[task_id]->eps_eval_gates) {
        if (stop && ((stop_check++ & 255) == 0) &&
            (stop->load(std::memory_order_relaxed) ||
             global_terminate.load(std::memory_order_relaxed))) return true;
        int v = abs(gate[c].out);
        if (len_size < (1 << maxR)) {
            result[v] = new Bitset();
            result[v] -> allocate(len_size);
        }
        else if (result[v] == nullptr) {
            result[v] = global_pool.allocate();
        }
        assert(gate[c].ins == 2);
        int l1 = gate[c][0], l2 = gate[c][1];
        int v1 = abs(l1), v2 = abs(l2);
        assert(result[v1] != nullptr && result[v2] != nullptr);
        if (gate[c].type == And)
            result[v]->ands(*result[v1], *result[v2], gate[c].out, l1, l2);
        else if (gate[c].type == Xor)
            result[v]->xors(*result[v1], *result[v2], gate[c].out, l1, l2);
    }
    int o = output >> 1;
    bool res = true;
    if (epcec_out[id].size() == 2) {
        Bitset* bitx = result[epcec_out[id][0]];
        Bitset* bity = result[epcec_out[id][1]];
        for (int i = 0; i < bitx -> m_size; i++)
            if (bitx->array[i] != bity->array[i]) {res = false; break;}
    } 
    else {
        Bitset& bit = *result[o];
        if (output & 1) bit.flip();
        for (int i = 0; i < bit.m_size; i++)
            if (bit.array[i] != 0) res = false;
    }
    return res;
}

bool Hydra2CEC::simulate_parallel_eps_plan(std::vector<Bitset*>& values, int task_id,
                                           std::atomic<int>* stop) {
    auto* current = task[task_id];
    int stop_check = 0;
    for (const auto& op : current->eps_operations) {
        if (stop && ((stop_check++ & 255) == 0) &&
            (stop->load(std::memory_order_relaxed) ||
             global_terminate.load(std::memory_order_relaxed))) return true;
        if (!values[op.output_slot]) values[op.output_slot] = global_pool.allocate();
        assert(values[op.lhs_slot] != nullptr && values[op.rhs_slot] != nullptr);
        if (op.type == And) {
            values[op.output_slot]->ands(*values[op.lhs_slot], *values[op.rhs_slot],
                                         op.output_lit, op.lhs_lit, op.rhs_lit);
        } else {
            assert(op.type == Xor);
            values[op.output_slot]->xors(*values[op.lhs_slot], *values[op.rhs_slot],
                                         op.output_lit, op.lhs_lit, op.rhs_lit);
        }
    }

    Bitset* bitx = values[current->eps_u_slot];
    Bitset* bity = values[current->eps_v_slot];
    assert(bitx != nullptr && bity != nullptr);
    for (int i = 0; i < bitx->m_size; ++i) {
        if (bitx->array[i] != bity->array[i]) return false;
    }
    return true;
}

int Hydra2CEC::run_eps(int thread_id, int task_id) {
    assert(task[task_id]->fanin_cone.size() > 0);
    int num_inputs = epcec_in[thread_id].size();
    assert(num_inputs == task[task_id]->PI.size());
    assert(num_inputs < maxR);
    if (num_inputs <= 6) {
        Bitset** result = new Bitset*[maxvar + 1]();
        for (int i = 0; i < num_inputs; i++) {
            result[epcec_in[thread_id][i]] = new Bitset();
            result[epcec_in[thread_id][i]] -> allocate(1LL << 6);
        }
        for (int i = 0; i < num_inputs; i++) {
            ull s = 0;
            for (int j = 0; j < (1LL << num_inputs); j++) {
                s <<= 1;
                if (j & (1 << (num_inputs - i - 1))) {
                    s |= 1;
                }
            }
            result[epcec_in[thread_id][i]]->array[0] = s;
        }
        bool res = simulate_eps_group(result, 1 << 6, thread_id, task_id);
        delete_local_eps_result(result, task[task_id]->fanin_cone);
        if (worker[thread_id]->need_terminated || global_terminate.load()) return -1;
        return res;
    }
    Bitset** result = new Bitset*[maxvar + 1]();
    for (int i = 0; i < num_inputs; i++) {
        result[epcec_in[thread_id][i]] = new Bitset();
        result[epcec_in[thread_id][i]] -> allocate(1LL << num_inputs);
    }
    int sz = 1 << epcec_in[thread_id].size();
    int unit = sz;
    for (int i = 0; i < epcec_in[thread_id].size(); i++) {
        int input_var = epcec_in[thread_id][i];
        unit >>= 1;
        if (unit >= 64) {
            const ull all_zero = 0;
            const ull all_one = ~all_zero;
            for (int j = 0; j < sz / 64; j++) {
                int value = (j * 64 / unit) % 2;
                if (value) result[input_var]->array[j] = all_one;
                else result[input_var]->array[j] = all_zero;
            }
        }
        else {
            for (int j = 0; j < 64; j++) {
                int value = (j >> (num_inputs - i - 1)) & 1;
                if (value) result[input_var]->reset(j);
                else result[input_var]->set(j);
            }
            for (int j = 1; j < sz / 64; j++) {
                result[input_var]->array[j] = result[input_var]->array[0];
            }
        }
    }
    bool res = simulate_eps_group(result, 1 << num_inputs, thread_id, task_id);
    delete_local_eps_result(result, task[task_id]->fanin_cone);
    if (worker[thread_id]->need_terminated || global_terminate.load()) return -1;
    return res;
}

bool Hydra2CEC::logic_simulation() {
    int R, w;
    if (rounds > 16) {
        rounds = 1 << (rounds - 16);
        R = 16;
    } 
    else {
        R = rounds;
        rounds = 1;
    }
    w = 1ll << R;

    int o = output >> 1;

    std::vector<int> eval_gates;
    eval_gates.reserve(gate.size());
    for (int c = 1; c < static_cast<int>(gate.size()); ++c) {
        if (gate[c].type != UNUSE && gate[c].ins > 0) eval_gates.push_back(c);
    }
    std::sort(eval_gates.begin(), eval_gates.end(), [&](int a, int b) {
        return topo_index[abs(gate[a].out)] < topo_index[abs(gate[b].out)];
    });

    std::vector<int> remaining_uses(maxvar + 1, 0);
    for (int c : eval_gates) {
        remaining_uses[abs(gate[c][0])]++;
        remaining_uses[abs(gate[c][1])]++;
    }
    remaining_uses[o]++;

    std::vector<int> slot_by_node(maxvar + 1, -1);
    std::vector<int> free_slots;
    int next_slot = 0;
    for (int i = 0; i < inputs; ++i) {
        slot_by_node[input[i]] = next_slot++;
    }

    std::vector<eps_operation> operations;
    operations.reserve(eval_gates.size());
    for (int c : eval_gates) {
        int lhs_lit = gate[c][0];
        int rhs_lit = gate[c][1];
        int lhs_node = abs(lhs_lit);
        int rhs_node = abs(rhs_lit);
        int output_node = abs(gate[c].out);
        assert(slot_by_node[lhs_node] >= 0 && slot_by_node[rhs_node] >= 0);

        int output_slot;
        if (free_slots.empty()) {
            output_slot = next_slot++;
        } else {
            output_slot = free_slots.back();
            free_slots.pop_back();
        }
        slot_by_node[output_node] = output_slot;
        operations.push_back({
            output_slot, slot_by_node[lhs_node], slot_by_node[rhs_node],
            gate[c].out, lhs_lit, rhs_lit, gate[c].type
        });

        auto release_node = [&](int node) {
            assert(remaining_uses[node] > 0);
            if (--remaining_uses[node] == 0) free_slots.push_back(slot_by_node[node]);
        };
        release_node(lhs_node);
        release_node(rhs_node);
        if (remaining_uses[output_node] == 0) free_slots.push_back(output_slot);
    }
    assert(slot_by_node[o] >= 0);
    std::unique_ptr<Bitset[]> values(new Bitset[next_slot]);
    for (int i = 0; i < next_slot; ++i) values[i].allocate(w);
    std::vector<ull> hash_values(maxvar + 1);

    std::vector<std::vector<int>> classes;
    classes.push_back(std::vector<int>());

    for (int i = 1; i <= maxvar; i++) {
        int c = cell[i].gate;
        if (!c || gate[c].type == UNUSE) continue;
        classes[0].push_back(i);
    }

    for (int rd = 0; rd < rounds; rd++) {
        for (int i = 0; i < inputs; i++) {
            int input_var = input[i];
            Bitset& value = values[slot_by_node[input_var]];
            value.random();
            value.hash();
            hash_values[input_var] = value.hashval;
        }

        for (const auto& op : operations) {
            Bitset& out = values[op.output_slot];
            if (op.type == And)
                out.ands(values[op.lhs_slot], values[op.rhs_slot],
                         op.output_lit, op.lhs_lit, op.rhs_lit);
            else if (op.type == Xor)
                out.xors(values[op.lhs_slot], values[op.rhs_slot],
                         op.output_lit, op.lhs_lit, op.rhs_lit);
            out.hash();
            hash_values[abs(op.output_lit)] = out.hashval;
        }

        std::vector<std::vector<int>> _classes;
        for (int i = 0; i < classes.size(); i++) {
            std::vector<int> &c = classes[i];
            std::unordered_map<ull, std::vector<int>> mp;
            for (int j = 0; j < c.size(); j++) {
                int var = c[j];
                mp[hash_values[var]].push_back(var);
            }

            for (auto& [k, v] : mp) {
                if (v.size() <= 1) continue;
                if (v.size() >= 20 && rd == rounds - 1) continue;
                _classes.push_back(v);
            }
        }
        classes = _classes;
        Bitset& res = values[slot_by_node[o]];
        if (output & 1) res.flip();
        for (int i = 0; i < res.m_size; i++) {
            if (res.array[i] == 0) continue;
            return false;
        }
    }

    for (auto& V : classes) {
        for (int j = 0; j < V.size(); j++) {
            for (int k = j + 1; k < V.size(); k++) {
                equal_pairs.push_back(std::make_pair(std::max(topo_index[V[j]], topo_index[V[k]]), std::make_pair(V[j], V[k])));
            }
        }
    }
    sort(equal_pairs.begin(), equal_pairs.end());
    return true;
}
