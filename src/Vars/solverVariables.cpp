#include "solverVariables.h"

DENS nsend;
ENER Esend;
double vth; //, vcs, mfp, gr, deltat;
double DionHFS, DionLFS, VionHFS, VionLFS;
double lambda;
Eigen::SparseMatrix<double, Eigen::RowMajor> Ds;
Eigen::SparseMatrix<double, Eigen::RowMajor> Vs;
Eigen::SparseMatrix<double, Eigen::RowMajor> A;
Eigen::SparseMatrix<double, Eigen::RowMajor> B;
Eigen::SparseMatrix<double, Eigen::RowMajor> C;
Eigen::SparseMatrix<double, Eigen::RowMajor> D;
std::vector<double> nuion;
double mfp;

double Z;  // charge state
double mu; // mass unit

Eigen::VectorXd x;
Eigen::VectorXd x2;
Eigen::VectorXd x3;
Eigen::VectorXd x4;

Eigen::VectorXd bnion;
Eigen::VectorXd bEion;
Eigen::VectorXd bEelec;

Eigen::VectorXd bnion1;
Eigen::VectorXd bEion1;
Eigen::VectorXd bEelec1;

Eigen::VectorXd Snneut;
Eigen::VectorXd SEneut;
Eigen::VectorXd Snion;
Eigen::VectorXd SEion;
Eigen::VectorXd SEelec;

std::vector<double> TH_array;
std::vector<double> TH2_array;

std::vector<double> nuH_array;
std::vector<double> nuH2_array;
std::vector<double> nuHi_array;
std::vector<double> nuH2i_array;
std::vector<double> nuH3i_array;
Eigen::VectorXd bnH, bnH2, bnHi, bnH2i, bnH3i;
Eigen::VectorXd bEH, bEH2;
Eigen::VectorXd bn1H, bn1H2;
Eigen::VectorXd bE1H, bE1H2;
Eigen::VectorXd SnH, SnH2;
Eigen::VectorXd SEH, SEH2;
Eigen::VectorXd SsnH2;
Eigen::VectorXd SsEH2;

std::vector<double> THeI_array;

std::vector<double> nuHeI_array;
std::vector<double> nuHeII_array;
std::vector<double> nuHeIII_array;

Eigen::VectorXd bnHeI;
Eigen::VectorXd bnHeII;
Eigen::VectorXd bnHeIII;
Eigen::VectorXd bEHeI;

Eigen::VectorXd bn1HeI;
Eigen::VectorXd bE1HeI;

Eigen::VectorXd SnHeI;
Eigen::VectorXd SEHeI;

Eigen::VectorXd SsnHeI;
Eigen::VectorXd SsEHeI;

std::vector<double> nuCI_array;

Eigen::VectorXd bnCI;

Eigen::VectorXd bn1CI;

Eigen::VectorXd bnCII;
Eigen::VectorXd bnCIII;
Eigen::VectorXd bnCIV;
Eigen::VectorXd bnCV;
Eigen::VectorXd SnCI;

Eigen::VectorXd SsnCI; //

std::vector<double> DH;
std::vector<double> DH2;

Eigen::SparseMatrix<double, Eigen::RowMajor> DHs;

Eigen::SparseMatrix<double, Eigen::RowMajor> DH2s;

// Size every grid-dependent global in this file to n radial points.
// Called once from allocateGrid() (grid.cpp) after the input file is read;
// add new NMESHP-sized globals of this file here.
void allocateSolverVariables(int n) {
    nuion.assign(n, 0.0);
    TH_array.assign(n, 0.0);
    TH2_array.assign(n, 0.0);
    nuH_array.assign(n, 0.0);
    nuH2_array.assign(n, 0.0);
    nuHi_array.assign(n, 0.0);
    nuH2i_array.assign(n, 0.0);
    nuH3i_array.assign(n, 0.0);
    THeI_array.assign(n, 0.0);
    nuHeI_array.assign(n, 0.0);
    nuHeII_array.assign(n, 0.0);
    nuHeIII_array.assign(n, 0.0);
    nuCI_array.assign(n, 0.0);
    DH.assign(n, 0.0);
    DH2.assign(n, 0.0);
    nsend.resize(n);
    Esend.resize(n);
    x.resize(2 * n);
    x2.resize(2 * n);
    x3.resize(2 * n);
    x4.resize(2 * n);
    bnion.resize(2 * n);
    bEion.resize(2 * n);
    bEelec.resize(2 * n);
    bnion1.resize(2 * n);
    bEion1.resize(2 * n);
    bEelec1.resize(2 * n);
    Snneut.resize(2 * n);
    SEneut.resize(2 * n);
    Snion.resize(2 * n);
    SEion.resize(2 * n);
    SEelec.resize(2 * n);
    bnH.resize(2 * n);
    bnH2.resize(2 * n);
    bnHi.resize(2 * n);
    bnH2i.resize(2 * n);
    bnH3i.resize(2 * n);
    bEH.resize(2 * n);
    bEH2.resize(2 * n);
    bn1H.resize(2 * n);
    bn1H2.resize(2 * n);
    bE1H.resize(2 * n);
    bE1H2.resize(2 * n);
    SnH.resize(2 * n);
    SnH2.resize(2 * n);
    SEH.resize(2 * n);
    SEH2.resize(2 * n);
    SsnH2.resize(2 * n);
    SsEH2.resize(2 * n);
    bnHeI.resize(2 * n);
    bnHeII.resize(2 * n);
    bnHeIII.resize(2 * n);
    bEHeI.resize(2 * n);
    bn1HeI.resize(2 * n);
    bE1HeI.resize(2 * n);
    SnHeI.resize(2 * n);
    SEHeI.resize(2 * n);
    SsnHeI.resize(2 * n);
    SsEHeI.resize(2 * n);
    bnCI.resize(2 * n);
    bn1CI.resize(2 * n);
    bnCII.resize(2 * n);
    bnCIII.resize(2 * n);
    bnCIV.resize(2 * n);
    bnCV.resize(2 * n);
    SnCI.resize(2 * n);
    SsnCI.resize(2 * n);
    Ds.resize(2 * n, 2 * n);
    Vs.resize(2 * n, 2 * n);
    DHs.resize(2 * n, 2 * n);
    DH2s.resize(2 * n, 2 * n);
}
