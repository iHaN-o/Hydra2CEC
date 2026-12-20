#include "Hydra2CEC.hpp"

basesolver::basesolver(Hydra2CEC* S) {
    controller = S;
    solving_state = 0;
    solving_engine = -1;
    need_terminated = 0;
    ksolver = nullptr;
}

void basesolver::SAT_solver_init() {
    kissat* solver = kissat_init();
    std::lock_guard<std::mutex> lock(controller->sat_solver_mutex);
    ksolver = solver;
}

void basesolver::terminate() {
    need_terminated = 1;
    if (solving_engine == 0 && solving_state == 1) {
        std::lock_guard<std::mutex> lock(controller->sat_solver_mutex);
        if (ksolver) kissat_terminate(ksolver);
    }
}
