#include "Hydra2CEC.hpp"

namespace {

void release_eps_slots(BitsetPool& pool, std::vector<Bitset*>& slots) {
    for (Bitset*& value : slots) {
        if (value) {
            pool.release(value);
            value = nullptr;
        }
    }
}

}

int Hydra2CEC::solve_parallel_eps_worker(int thread_id, RunningTask& rt) {
    int task_id = rt.task_id;
    int num_inputs = task[task_id]->PI.size();
    int extra_len = num_inputs - maxR;
    ull total = 1ULL << extra_len;
    auto& values = thread_data[thread_id].eps_slots;
    values.resize(task[task_id]->eps_slot_count, nullptr);

    worker[thread_id]->solving_engine = 1;

    int sz = 1 << maxR;
    int unit = sz;
    for (int i = extra_len; i < num_inputs; ++i) {
        int input_slot = i;
        if (!values[input_slot]) values[input_slot] = global_pool.allocate();
        unit >>= 1;
        if (unit >= 64) {
            const ull all_zero = 0;
            const ull all_one = ~all_zero;
            for (int j = 0; j < sz / 64; ++j) {
                int value = (j * 64 / unit) % 2;
                values[input_slot]->array[j] = value ? all_one : all_zero;
            }
        } else {
            for (int j = 0; j < 64; ++j) {
                int value = (j >> (num_inputs - i - 1)) & 1;
                if (value) values[input_slot]->reset(j);
                else values[input_slot]->set(j);
            }
            for (int j = 1; j < sz / 64; ++j)
                values[input_slot]->array[j] = values[input_slot]->array[0];
        }
    }

    while (!rt.stop.load(std::memory_order_relaxed) &&
           !global_terminate.load(std::memory_order_relaxed)) {
        ull extra_values = rt.eps_next_extra.fetch_add(1, std::memory_order_relaxed);
        if (extra_values >= total) break;

        for (int i = 0; i < extra_len; ++i) {
            int input_slot = i;
            ull val = extra_values & (1ULL << (extra_len - i - 1));
            if (val) val = ~0ULL;
            if (!values[input_slot]) values[input_slot] = global_pool.allocate();
            for (int j = 0; j < values[input_slot]->m_size; ++j)
                values[input_slot]->array[j] = val;
        }

        int ok = simulate_parallel_eps_plan(values, task_id, &rt.stop);
        if (!ok) {
            release_eps_slots(global_pool, values);
            return 0;
        }
    }

    release_eps_slots(global_pool, values);
    if (rt.stop.load(std::memory_order_relaxed) || global_terminate.load(std::memory_order_relaxed)) return -1;
    return 1;
}
