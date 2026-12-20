#ifndef HYDRA2CEC_PARAS_HPP
#define HYDRA2CEC_PARAS_HPP

struct Hydra2CEC;

int parse_hydra2cec_parameters(Hydra2CEC* S, int argc, char* argv[], int start);
void print_hydra2cec_usage(const char* program, const Hydra2CEC* S);

#endif
