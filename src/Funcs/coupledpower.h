#ifndef COUPLEDPOWER_H
#define COUPLEDPOWER_H

// Libraries
#include <cmath>
#include <fstream>
#include <cstdlib>
#include <unistd.h>
#include <chrono>

// Variable definitions
#include "../Vars/globalVariables.h"
#include "../Vars/graydat.h"
#include "../Vars/matrixh.h"
#include "../Vars/positions.h"
#include "../Vars/reactionrates.h"
#include "../Vars/simparam.h"

// The Fortran rfpower interface of the old KIPT module was removed: it was never
// called, and its compile-time NPOINTS = NMESHP array sizes are incompatible with a
// runtime grid size. Restore from git history (before runtime nmeshp) if needed.

Eigen::VectorXd interpolateData(const Eigen::VectorXd &, const Eigen::VectorXd &, const Eigen::VectorXd &);
std::string trim(const std::string &);
void coupledpower(const double &, double &);

void bproptone_func();
void bgray_func();
void bram_func();
void bnefix_func();
void bfixpowerfrac_func();
void bnopower_func();
void bTOMAS_func();
void bTOMASIC_func(const double &freq);
void bTOMASEC_ARTHUR_func(const double &freq);
double rfInputChange();
void bicatlhr_func();
void bmanuel_func(bool);
void bICWC_func();

#endif // COUPLEDPOWER_H
