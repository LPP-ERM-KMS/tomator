#ifndef GRID_H
#define GRID_H

// Runtime radial grid size. NMESHP (simparam.h) is set from "nmeshp" in the
// input file, then allocateGrid() sizes every grid-dependent global array.
void allocateGrid(int n);

void allocateGlobalVariables(int n);
void allocatePositions(int n);
void allocateSolverVariables(int n);

#endif // GRID_H
