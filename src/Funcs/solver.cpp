#include "solver.h"
#include "blockTri.h"

// Insert a 2x2 block of zeros into a sparse matrix at block position (i, j)
template <typename SparseMatrixType>
inline void insertBlock(SparseMatrixType& M, int i, int j)
{
    M.insert(2 * i,     2 * j)     = 0.0;
    M.insert(2 * i + 1, 2 * j)     = 0.0;
    M.insert(2 * i,     2 * j + 1) = 0.0;
    M.insert(2 * i + 1, 2 * j + 1) = 0.0;
}

// Initialize the sparsity pattern for one matrix.
// Each mesh point couples only to itself and its immediate neighbors.
template <typename SparseMatrixType>
void initializeMatrix(SparseMatrixType& M)
{
    // Optional but highly recommended for Eigen sparse matrices:
    // each row contains at most 3 neighboring blocks,
    // each block has 2 columns, so up to 6 nonzeros per row.
    M.reserve(Eigen::VectorXi::Constant(2 * NMESHP, 6));

    for (int i = 0; i < NMESHP; ++i) {
        const int jmin = std::max(0, i - 1);
        const int jmax = std::min(NMESHP - 1, i + 1);

        for (int j = jmin; j <= jmax; ++j) {
            insertBlock(M, i, j);
        }
    }

    // Finalize the sparse structure for efficient future coefficient updates.
    M.makeCompressed();
}

void solverInit()
{
    blockTriInit();

    // Set solver tolerances
    solver.setTolerance(solvertolerance);
    solver2.setTolerance(solvertolerance);
    solver3.setTolerance(solvertolerance);
    solver4.setTolerance(solvertolerance);

    // Build sparse matrix structures
    initializeMatrix(Ds);
    initializeMatrix(Vs);
    initializeMatrix(DHs);
    initializeMatrix(DH2s);
}

namespace {
using Vec = std::vector<double>;

// (value, slope) arrays <-> interleaved Hermite vector
void gather(Eigen::VectorXd &b, const Vec &v, const Vec &xv) {
    double *p = b.data();
    for (int im = 0; im < NMESHP; ++im) {
        p[2 * im] = v[im];
        p[2 * im + 1] = xv[im];
    }
}
void gatherSource(Eigen::VectorXd &b, const Vec &v) {
    double *p = b.data();
    for (int im = 0; im < NMESHP; ++im) {
        p[2 * im] = v[im];
        p[2 * im + 1] = 0.0;
    }
}
void scatterAdd(const Eigen::VectorXd &b, Vec &v, Vec &xv, double f = 1.0) {
    const double *p = b.data();
    for (int im = 0; im < NMESHP; ++im) {
        v[im] += p[2 * im] * f;
        xv[im] += p[2 * im + 1] * f;
    }
}
void floorCopy(Vec &dst, const Vec &src, double lo) {
    for (int im = 0; im < NMESHP; ++im) dst[im] = src[im] < lo ? lo : src[im];
}
void rate(Vec &d, const Vec &next, const Vec &now) {
    for (int im = 0; im < NMESHP; ++im) d[im] = (next[im] - now[im]) / dtnew;
}

// Share of the electron energy carried along with ion species n of charge z
void electronShare(double z, const Vec &n, const Vec &n1) {
    double *b = bEelec.data(), *b1 = bEelec1.data(), *se = SEelec.data();
    for (int im = 0; im < NMESHP; ++im) {
        b[2 * im] = Er.Ee[im] * z * n[im] / nr.ne[im];
        b[2 * im + 1] = Er.xEe[im] * z * n[im] / nr.ne[im];
        b1[2 * im] = Er1.Ee[im] * z * n1[im] / nr1.ne[im];
        b1[2 * im + 1] = Er1.xEe[im] * z * n1[im] / nr1.ne[im];
        se[2 * im] = dEr.dEe[im] * z * n[im] / nr.ne[im];
        se[2 * im + 1] = 0.0;
    }
}
void addElectrons() {
    scatterAdd(bnion, nsend.ne, nsend.xne, Z);
    scatterAdd(bEelec, Esend.Ee, Esend.xEe);
}

// H+, H2+, H3+, He+, He++
void ionTransport(double tstep, double z, double m, const Vec &n, const Vec &xn, const Vec &E, const Vec &xE,
                  const Vec &n1, const Vec &xn1, const Vec &E1, const Vec &xE1, const Vec &dn, const Vec &dE,
                  Vec &ns, Vec &xns, Vec &Es_, Vec &xEs) {
    Z = z;
    mu = m;
    gather(bnion, n, xn);
    gather(bEion, E, xE);
    gather(bnion1, n1, xn1);
    gather(bEion1, E1, xE1);
    electronShare(z, n, n1);
    gatherSource(Snion, dn);
    gatherSource(SEion, dE);
    transportions(tstep);
    addElectrons();
    scatterAdd(bnion, ns, xns);
    scatterAdd(bEion, Es_, xEs);
}

// Carbon ions: fixed temperature of 3 eV, no energy equation. SEion is not set here, as before.
void carbonTransport(double tstep, double z, const Vec &n, const Vec &xn, const Vec &n1, const Vec &xn1,
                     const Vec &dn, Vec &ns, Vec &xns) {
    Z = z;
    mu = 12.0;
    gather(bnion, n, xn);
    gather(bnion1, n1, xn1);
    for (int i = 0; i < 2 * NMESHP; ++i) {
        bEion[i] = 3.0 / 2.0 * bnion[i] * 3.0;
        bEion1[i] = 3.0 / 2.0 * bnion1[i] * 3.0;
    }
    electronShare(z, n, n1);
    gatherSource(Snion, dn);
    if (bimpur) transportions(tstep);
    addElectrons();
    scatterAdd(bnion, ns, xns);
}
} // namespace

void solverAb_x() {
    const double tstep = dtnew;
    nsend.zero();
    Esend.zero();

    DionLFS = 0.0; // reset
    DionHFS = 0.0;
    int nil = 0;
    int nih = 0;
    VionLFS = 0.0;
    VionHFS = 0.0;
    int im = 1;
    while (aR[im] < lHFS) {
        DionHFS += Dion[im];
        VionHFS += Vionh[im];
        ++nih;
        ++im;
    }

    im = NMESHP - 2;
    while (aR[im] > lLFS) {
        DionLFS += Dion[im];
        VionLFS += Vionh[im];
        ++nil;
        --im;
    }

    im = 0;
    while (aR[im] < lHFS) {
        Dion[im] = DionHFS / nih;
        Vionh[im] = VionHFS / nih;
        ++im;
    }

    im = NMESHP - 1;
    while (aR[im] > lLFS) {
        Dion[im] = DionLFS / nil;
        Vionh[im] = VionLFS / nil;
        --im;
    }

    DionHFS = Dion[0];           // min 1.0e4;
    DionLFS = Dion[NMESHP - 1];  // min 1.0e4;
    VionHFS = Vionh[0];          // min 1.0e4;
    VionLFS = Vionh[NMESHP - 1]; // min 1.0e4;

    // double Tion[NMESHP];
    // Initialization moved to precompiler

    // Following section moved from transportions to the following column (because it does not need te be recalculated for every situation)

    assembleDiff(Dionb, Dion);
    assembleConv(Vionb, Vion);
    luIonN.factor(Tb, &Dionb, -coef1 * tstep, &Vionb, coef1 * tstep);
    luIonE.factor(Tb, &Dionb, -coef1 * gEd * tstep, &Vionb, coef1 * gEv * tstep);

    // Ions
    ionTransport(tstep, 1.0, 1.0, nr.nHi, nr.xnHi, Er.EHi, Er.xEHi, nr1.nHi, nr1.xnHi, Er1.EHi, Er1.xEHi,
                 dnr.dnHi, dEr.dEHi, nsend.nHi, nsend.xnHi, Esend.EHi, Esend.xEHi);
    ionTransport(tstep, 1.0, 2.0, nr.nH2i, nr.xnH2i, Er.EH2i, Er.xEH2i, nr1.nH2i, nr1.xnH2i, Er1.EH2i, Er1.xEH2i,
                 dnr.dnH2i, dEr.dEH2i, nsend.nH2i, nsend.xnH2i, Esend.EH2i, Esend.xEH2i);
    ionTransport(tstep, 1.0, 3.0, nr.nH3i, nr.xnH3i, Er.EH3i, Er.xEH3i, nr1.nH3i, nr1.xnH3i, Er1.EH3i, Er1.xEH3i,
                 dnr.dnH3i, dEr.dEH3i, nsend.nH3i, nsend.xnH3i, Esend.EH3i, Esend.xEH3i);
    ionTransport(tstep, 1.0, 4.0, nr.nHeII, nr.xnHeII, Er.EHeII, Er.xEHeII, nr1.nHeII, nr1.xnHeII, Er1.EHeII, Er1.xEHeII,
                 dnr.dnHeII, dEr.dEHeII, nsend.nHeII, nsend.xnHeII, Esend.EHeII, Esend.xEHeII);
    ionTransport(tstep, 2.0, 4.0, nr.nHeIII, nr.xnHeIII, Er.EHeIII, Er.xEHeIII, nr1.nHeIII, nr1.xnHeIII, Er1.EHeIII, Er1.xEHeIII,
                 dnr.dnHeIII, dEr.dEHeIII, nsend.nHeIII, nsend.xnHeIII, Esend.EHeIII, Esend.xEHeIII);
    carbonTransport(tstep, 1.0, nr.nCII, nr.xnCII, nr1.nCII, nr1.xnCII, dnr.dnCII, nsend.nCII, nsend.xnCII);
    carbonTransport(tstep, 2.0, nr.nCIII, nr.xnCIII, nr1.nCIII, nr1.xnCIII, dnr.dnCIII, nsend.nCIII, nsend.xnCIII);
    carbonTransport(tstep, 3.0, nr.nCIV, nr.xnCIV, nr1.nCIV, nr1.xnCIV, dnr.dnCIV, nsend.nCIV, nsend.xnCIV);
    carbonTransport(tstep, 4.0, nr.nCV, nr.xnCV, nr1.nCV, nr1.xnCV, dnr.dnCV, nsend.nCV, nsend.xnCV);

    // H and H2
    TH_array = Tr.TH;
    TH2_array = Tr.TH2;
    floorCopy(nuH_array, colrate.nuH, 1.0e3);
    floorCopy(nuH2_array, colrate.nuH2, 1.0e3);
    gather(bnH, nr.nH, nr.xnH);
    gather(bEH, Er.EH, Er.xEH);
    gather(bnH2, nr.nH2, nr.xnH2);
    gather(bEH2, Er.EH2, Er.xEH2);
    gather(bn1H, nr1.nH, nr1.xnH);
    gather(bE1H, Er1.EH, Er1.xEH);
    gather(bn1H2, nr1.nH2, nr1.xnH2);
    gather(bE1H2, Er1.EH2, Er1.xEH2);
    gatherSource(SnH, dnr.dnH);
    gatherSource(SEH, dEr.dEH);
    gatherSource(SnH2, dnr.dnH2);
    gatherSource(SEH2, dEr.dEH2);
    transpH(tstep);
    scatterAdd(bnH, nsend.nH, nsend.xnH);
    scatterAdd(bEH, Esend.EH, Esend.xEH);
    scatterAdd(bnH2, nsend.nH2, nsend.xnH2);
    scatterAdd(bEH2, Esend.EH2, Esend.xEH2);

    // He
    THeI_array = Tr.THeI;
    floorCopy(nuHeI_array, colrate.nuHeI, 1.0e3);
    gather(bnHeI, nr.nHeI, nr.xnHeI);
    gather(bEHeI, Er.EHeI, Er.xEHeI);
    gather(bn1HeI, nr1.nHeI, nr1.xnHeI);
    gather(bE1HeI, Er1.EHeI, Er1.xEHeI);
    gatherSource(SnHeI, dnr.dnHeI);
    gatherSource(SEHeI, dEr.dEHeI);
    transpHe(tstep);
    scatterAdd(bnHeI, nsend.nHeI, nsend.xnHeI);
    scatterAdd(bEHeI, Esend.EHeI, Esend.xEHeI);

    // C
    gather(bnCI, nr.nCI, nr.xnCI);
    if (bimpur) {
        for (int im = 0; im < NMESHP; ++im)
            nuCI_array[im] = std::max(0.33 * (colrate.nuHeI[im] + colrate.nuH[im] + colrate.nuH2[im]), 1.0e3);
        gather(bn1CI, nr1.nCI, nr1.xnCI);
        gather(bnCII, nr.nCII, nr.xnCII);
        gather(bnCIII, nr.nCIII, nr.xnCIII);
        gather(bnCIV, nr.nCIV, nr.xnCIV);
        gather(bnCV, nr.nCV, nr.xnCV);
        gatherSource(SnCI, dnr.dnCI);
        SsnCI.setZero();
        transpC(tstep);
    }
    scatterAdd(bnCI, nsend.nCI, nsend.xnCI);

    // Rates of change over this step
    rate(dnr_cn.dne, nsend.ne, nr.ne);
    rate(dnr_cn.dxne, nsend.xne, nr.xne);
    rate(dnr_cn.dnH, nsend.nH, nr.nH);
    rate(dnr_cn.dxnH, nsend.xnH, nr.xnH);
    rate(dnr_cn.dnH2, nsend.nH2, nr.nH2);
    rate(dnr_cn.dxnH2, nsend.xnH2, nr.xnH2);
    rate(dnr_cn.dnHi, nsend.nHi, nr.nHi);
    rate(dnr_cn.dxnHi, nsend.xnHi, nr.xnHi);
    rate(dnr_cn.dnH2i, nsend.nH2i, nr.nH2i);
    rate(dnr_cn.dxnH2i, nsend.xnH2i, nr.xnH2i);
    rate(dnr_cn.dnH3i, nsend.nH3i, nr.nH3i);
    rate(dnr_cn.dxnH3i, nsend.xnH3i, nr.xnH3i);
    rate(dnr_cn.dnHeI, nsend.nHeI, nr.nHeI);
    rate(dnr_cn.dxnHeI, nsend.xnHeI, nr.xnHeI);
    rate(dnr_cn.dnHeII, nsend.nHeII, nr.nHeII);
    rate(dnr_cn.dxnHeII, nsend.xnHeII, nr.xnHeII);
    rate(dnr_cn.dnHeIII, nsend.nHeIII, nr.nHeIII);
    rate(dnr_cn.dxnHeIII, nsend.xnHeIII, nr.xnHeIII);
    rate(dnr_cn.dnCI, nsend.nCI, nr.nCI);
    rate(dnr_cn.dxnCI, nsend.xnCI, nr.xnCI);
    rate(dnr_cn.dnCII, nsend.nCII, nr.nCII);
    rate(dnr_cn.dxnCII, nsend.xnCII, nr.xnCII);
    rate(dnr_cn.dnCIII, nsend.nCIII, nr.nCIII);
    rate(dnr_cn.dxnCIII, nsend.xnCIII, nr.xnCIII);
    rate(dnr_cn.dnCIV, nsend.nCIV, nr.nCIV);
    rate(dnr_cn.dxnCIV, nsend.xnCIV, nr.xnCIV);
    rate(dnr_cn.dnCV, nsend.nCV, nr.nCV);
    rate(dnr_cn.dxnCV, nsend.xnCV, nr.xnCV);
    rate(dEr_cn.dEe, Esend.Ee, Er.Ee);
    rate(dEr_cn.dxEe, Esend.xEe, Er.xEe);
    rate(dEr_cn.dEH, Esend.EH, Er.EH);
    rate(dEr_cn.dxEH, Esend.xEH, Er.xEH);
    rate(dEr_cn.dEH2, Esend.EH2, Er.EH2);
    rate(dEr_cn.dxEH2, Esend.xEH2, Er.xEH2);
    rate(dEr_cn.dEHi, Esend.EHi, Er.EHi);
    rate(dEr_cn.dxEHi, Esend.xEHi, Er.xEHi);
    rate(dEr_cn.dEH2i, Esend.EH2i, Er.EH2i);
    rate(dEr_cn.dxEH2i, Esend.xEH2i, Er.xEH2i);
    rate(dEr_cn.dEH3i, Esend.EH3i, Er.EH3i);
    rate(dEr_cn.dxEH3i, Esend.xEH3i, Er.xEH3i);
    rate(dEr_cn.dEHeI, Esend.EHeI, Er.EHeI);
    rate(dEr_cn.dxEHeI, Esend.xEHeI, Er.xEHeI);
    rate(dEr_cn.dEHeII, Esend.EHeII, Er.EHeII);
    rate(dEr_cn.dxEHeII, Esend.xEHeII, Er.xEHeII);
    rate(dEr_cn.dEHeIII, Esend.EHeIII, Er.EHeIII);
    rate(dEr_cn.dxEHeIII, Esend.xEHeIII, Er.xEHeIII);
}
