#include "globalVariables.h"

DENS nr, nr_m1, nr_p1;
TEMP Tr;
ENER Er, Er_m1, Er_p1;
dDENS dnr;
dENER dEr;
dDENS dnr_cn;
dENER dEr_cn;
CRATE colrate;
CRATE colrateRF;
POWER Power;

std::vector<double> Te_RF;
std::vector<double> ne_RF;
std::vector<double> nHi_RF;
std::vector<double> nH2i_RF;
std::vector<double> nH3i_RF;
std::vector<double> nHeII_RF;
std::vector<double> nHeIII_RF;
std::vector<double> dne_RF;
std::vector<double> dnHi_RF;
std::vector<double> dnH2i_RF;
std::vector<double> dnH3i_RF;
std::vector<double> dnHeII_RF;
std::vector<double> dnHeIII_RF;
std::vector<double> PRFe_id;
std::vector<double> PRFHi_id;
std::vector<double> PRFH2i_id;
std::vector<double> PRFH3i_id;
std::vector<double> PRFHeII_id;
std::vector<double> PRFHeIII_id;
std::vector<double> PRFe_array_stat;
std::vector<double> PRFHi_array_stat;
std::vector<double> PRFH2i_array_stat;
std::vector<double> PRFH3i_array_stat;
std::vector<double> PRFHeII_array_stat;
std::vector<double> PRFHeIII_array_stat;

double tmain = t0;
double tRF = t0;
double dtcalc = 0.0;

double dt = 0;
double dt2 = 0;
double dt3 = 0;
double dtnew = dtinit;
double drval = 0.0;
double drval2 = 0.0;
double drval3 = 0.0;
double drval4 = 0.0;
double drmax = 0;
double drmax2 = 0;
double drmax3 = 0;
double drmax4 = 0;

int cnt_save = 0;
int cnt_loop = 1;
double dtout = 0;
int Nit = 0;
int NitOut = Nit + Nloopsave;

double nefact;

double pecabs;
double nHeI0; // constant op de uiterste gridpunten
double nH20;  // constant op de uiterste gridpunten
double nCI0;

std::vector<double> Pabs1;
std::vector<double> Pabs2;
std::vector<double> Pabs3;
std::vector<double> Pabs4;

std::vector<double> Dionh;
std::vector<double> Dion;
std::vector<double> Vionh;
std::vector<double> Vion;
double mfpi = 0.0;
double gri = 0.0;

double nui = 0.0;

double coef1 = 0, coef2 = 0, coef3 = 0;

Eigen::BiCGSTAB<Eigen::SparseMatrix<double>, Eigen::IncompleteLUT<double>> solver;
Eigen::BiCGSTAB<Eigen::SparseMatrix<double>, Eigen::IncompleteLUT<double>> solver2;
Eigen::BiCGSTAB<Eigen::SparseMatrix<double>, Eigen::IncompleteLUT<double>> solver3;
Eigen::BiCGSTAB<Eigen::SparseMatrix<double>, Eigen::IncompleteLUT<double>> solver4;

int mytid = 0;

double PIerrorD = Dini;
double Dfsave = 10.0;
double PIerrorV = Vini;
double Vfsave = 100.0;
double PIerrorP = Pini;

double alphaval;

std::vector<double> PRFe_array;
std::vector<double> PRFHi_array;
std::vector<double> PRFH2i_array;
std::vector<double> PRFH3i_array;
std::vector<double> PRFHeII_array;
std::vector<double> PRFHeIII_array;

double AverageTimer = 0.0;
double AvTimeStep = 0.0;
double StepTimer[9] = {0.0};
double ColTimer = 0.0;
double ParTimer = 0.0;
double RFTimer = 0.0;
double TimeStepTimer = 0.0;

double oldtstep = 0.0;
double olddaccur = 0.0;

DENS n_save = nr;
ENER E_save = Er;
int convsave = (int)(convsavetime / dtsave);
int convsavemin = (int)(convsavetime * 0.1 / dtsave);
int convsavemax = convsave;
int convsavecount = 0;
double tdifmax = 0.0;
double tdifne = 0.0;
double tdifTe = 0.0;
double minstopcrit = 5e6;
double tsum = 0.0;

DENS nRF_save;
ENER ERF_save;
double Rfdif = 0;
double Rfdifmax = 0;
double dtRFtemp = 0.0;
double dtRFnunc = 0.0;

DENS nr1 = nr;
DENS nr1bis;
ENER Er1 = Er;
ENER Er1bis;

// Size every grid-dependent global in this file to n radial points.
// Called once from allocateGrid() (grid.cpp) after the input file is read;
// add new NMESHP-sized globals of this file here.
void allocateGlobalVariables(int n) {
    Te_RF.assign(n, 0.0);
    ne_RF.assign(n, 0.0);
    nHi_RF.assign(n, 0.0);
    nH2i_RF.assign(n, 0.0);
    nH3i_RF.assign(n, 0.0);
    nHeII_RF.assign(n, 0.0);
    nHeIII_RF.assign(n, 0.0);
    dne_RF.assign(n, 0.0);
    dnHi_RF.assign(n, 0.0);
    dnH2i_RF.assign(n, 0.0);
    dnH3i_RF.assign(n, 0.0);
    dnHeII_RF.assign(n, 0.0);
    dnHeIII_RF.assign(n, 0.0);
    PRFe_id.assign(n, 0.0);
    PRFHi_id.assign(n, 0.0);
    PRFH2i_id.assign(n, 0.0);
    PRFH3i_id.assign(n, 0.0);
    PRFHeII_id.assign(n, 0.0);
    PRFHeIII_id.assign(n, 0.0);
    PRFe_array_stat.assign(n, 0.0);
    PRFHi_array_stat.assign(n, 0.0);
    PRFH2i_array_stat.assign(n, 0.0);
    PRFH3i_array_stat.assign(n, 0.0);
    PRFHeII_array_stat.assign(n, 0.0);
    PRFHeIII_array_stat.assign(n, 0.0);
    Pabs1.assign(n, 0.0);
    Pabs2.assign(n, 0.0);
    Pabs3.assign(n, 0.0);
    Pabs4.assign(n, 0.0);
    Dionh.assign(n, 0.0);
    Dion.assign(n, 0.0);
    Vionh.assign(n, 0.0);
    Vion.assign(n, 0.0);
    PRFe_array.assign(n, 0.0);
    PRFHi_array.assign(n, 0.0);
    PRFH2i_array.assign(n, 0.0);
    PRFH3i_array.assign(n, 0.0);
    PRFHeII_array.assign(n, 0.0);
    PRFHeIII_array.assign(n, 0.0);
    nr.resize(n);
    nr_m1.resize(n);
    nr_p1.resize(n);
    Tr.resize(n);
    Er.resize(n);
    Er_m1.resize(n);
    Er_p1.resize(n);
    dnr.resize(n);
    dEr.resize(n);
    dnr_cn.resize(n);
    dEr_cn.resize(n);
    colrate.resize(n);
    colrateRF.resize(n);
    Power.resize(n);
    n_save.resize(n);
    E_save.resize(n);
    nRF_save.resize(n);
    ERF_save.resize(n);
    nr1.resize(n);
    nr1bis.resize(n);
    Er1.resize(n);
    Er1bis.resize(n);
}
