#include "Hydra2CEC.hpp"

int main(int argc, char* argv[]) {
    Hydra2CEC* S = Hydra2CEC_init(argc, argv);
    int res = S->solve_fixed();

    if (res == 1) printf("Networks are equivalent\n");
    else if (res == 0) printf("Networks are not equivalent\n");
    else printf("UNKNOWN\n");

    return 0;
}
