#include "grid.h"
#include "simparam.h"

#include <cstdlib>
#include <iostream>

void allocateGrid(int n) {
    if (n < 3) {
        std::cerr << "\033[1;31m[Error]: nmeshp must be at least 3 (got " << n << ")\033[0m" << std::endl;
        exit(EXIT_FAILURE);
    }
    NMESHP = n;
    allocateGlobalVariables(n);
    allocatePositions(n);
    allocateSolverVariables(n);
}
