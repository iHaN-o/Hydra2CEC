#include "Hydra2CEC.hpp"
#include "utils/bitset.h"
  
extern "C" {
    #include "utils/aiger.h"
}
void Hydra2CEC::aiger_preprocess() {
    aiger_read_from_file(aig, file);
    maxvar = aig->maxvar;
    output = aig->outputs[0].lit;
    inputs = aig->num_inputs;
    use1 = new int[maxvar + 1];
    use2 = new int[maxvar + 1];
    q1 = new int[maxvar + 1];
    q2 = new int[maxvar + 1];
    node2task = new std::vector<int>[maxvar + 1];
    is_input = new int[maxvar + 1];
    used = new int[maxvar + 1];
    topo_counter = new int[maxvar + 1];
    cell = new type_cell[maxvar + 1];
    topo_index = new int[maxvar + 1];
    used_var = new int*[thread_num];
    queue = new int*[thread_num];
    epcec_in = new std::vector<int>[thread_num];
    epcec_out = new std::vector<int>[thread_num];
    local_stamp = new int[thread_num];
    for (int i = 0; i < thread_num; i++) {
        queue[i] = new int[maxvar + 1]; 
        used_var[i] = new int[maxvar + 1];
        local_stamp[i] = 0;
    }
    par = new int[maxvar + 1];
    xors_bot = new int[maxvar + 1];
    bucket = new int[maxvar + 1]();
    gate.reserve(aig->num_ands + 1);
    gate.emplace_back();
    for (int i = 0; i < aig->num_ands; i++) {
        auto g = aig->ands[i];
        int o  = aiger_lit2var(g.lhs);
        int i0 = aiger_lit2var(g.rhs0);
        int i1 = aiger_lit2var(g.rhs1);
        gate.emplace_back();
        int id = gate.size() - 1;
        gate[id].push_in(i0 * (g.rhs0 & 1 ? -1 : 1));
        gate[id].push_in(i1 * (g.rhs1 & 1 ? -1 : 1));
        gate[id].out = o;
        cell[o] = type_cell{0, id};
    }
    input = new int[inputs];
    for (int i = 0; i < inputs; i++) input[i] = aig->inputs[i].lit >> 1; 
    for (int i = 1; i <= maxvar; i++) used[i] = is_input[i] = 0;
    for (int i = 1; i < gate.size(); i++) {
        used[abs(gate[i][0])] = 1;
        used[abs(gate[i][1])] = 1;
    }
    int k = 0;
    for (int i = 0; i < inputs; i++)
        if (used[input[i]])
            input[k++] = input[i];
    inputs =  k;
    for (int i = 0; i < inputs; i++) is_input[input[i]] = 1; 
    
    if (maxvar > 100000) {
        if (!eps_limit_from_cli) eps_limit = 30;
        if (!ignore_size_from_cli) {
            ignore_size = 100;
            if (maxvar > 1000000) ignore_size = 200;
        }
    }
}
