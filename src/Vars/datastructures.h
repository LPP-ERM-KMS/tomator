#ifndef DATASTRUCTURES_H
#define DATASTRUCTURES_H

#include "simparam.h"
#include <vector>

// Data structures
struct DENS {
    std::vector<double> ne, nH, nH2, nHi, nH2i, nH3i;
    std::vector<double> nHeI, nHeII, nHeIII;
    std::vector<double> nCI, nCII, nCIII, nCIV, nCV;
    std::vector<double> xne, xnH, xnH2, xnHi, xnH2i, xnH3i;
    std::vector<double> xnHeI, xnHeII, xnHeIII;
    std::vector<double> xnCI, xnCII, xnCIII, xnCIV, xnCV;

    void resize(int n) {
        ne.assign(n, 0.0);
        nH.assign(n, 0.0);
        nH2.assign(n, 0.0);
        nHi.assign(n, 0.0);
        nH2i.assign(n, 0.0);
        nH3i.assign(n, 0.0);
        nHeI.assign(n, 0.0);
        nHeII.assign(n, 0.0);
        nHeIII.assign(n, 0.0);
        nCI.assign(n, 0.0);
        nCII.assign(n, 0.0);
        nCIII.assign(n, 0.0);
        nCIV.assign(n, 0.0);
        nCV.assign(n, 0.0);
        xne.assign(n, 0.0);
        xnH.assign(n, 0.0);
        xnH2.assign(n, 0.0);
        xnHi.assign(n, 0.0);
        xnH2i.assign(n, 0.0);
        xnH3i.assign(n, 0.0);
        xnHeI.assign(n, 0.0);
        xnHeII.assign(n, 0.0);
        xnHeIII.assign(n, 0.0);
        xnCI.assign(n, 0.0);
        xnCII.assign(n, 0.0);
        xnCIII.assign(n, 0.0);
        xnCIV.assign(n, 0.0);
        xnCV.assign(n, 0.0);
    }
};
struct ENER {
    std::vector<double> Ee, EH, EH2, EHi, EH2i, EH3i;
    std::vector<double> EHeI, EHeII, EHeIII;
    std::vector<double> xEe, xEH, xEH2, xEHi, xEH2i, xEH3i;
    std::vector<double> xEHeI, xEHeII, xEHeIII;

    void resize(int n) {
        Ee.assign(n, 0.0);
        EH.assign(n, 0.0);
        EH2.assign(n, 0.0);
        EHi.assign(n, 0.0);
        EH2i.assign(n, 0.0);
        EH3i.assign(n, 0.0);
        EHeI.assign(n, 0.0);
        EHeII.assign(n, 0.0);
        EHeIII.assign(n, 0.0);
        xEe.assign(n, 0.0);
        xEH.assign(n, 0.0);
        xEH2.assign(n, 0.0);
        xEHi.assign(n, 0.0);
        xEH2i.assign(n, 0.0);
        xEH3i.assign(n, 0.0);
        xEHeI.assign(n, 0.0);
        xEHeII.assign(n, 0.0);
        xEHeIII.assign(n, 0.0);
    }
};
struct TEMP {
    std::vector<double> Te, TH, TH2, THi, TH2i, TH3i;
    std::vector<double> THeI, THeII, THeIII;

    void resize(int n) {
        Te.assign(n, 0.0);
        TH.assign(n, 0.0);
        TH2.assign(n, 0.0);
        THi.assign(n, 0.0);
        TH2i.assign(n, 0.0);
        TH3i.assign(n, 0.0);
        THeI.assign(n, 0.0);
        THeII.assign(n, 0.0);
        THeIII.assign(n, 0.0);
    }
};
struct dDENS {
    std::vector<double> dne, dnH, dnH2, dnHi, dnH2i, dnH3i;
    std::vector<double> dnHeI, dnHeII, dnHeIII;
    std::vector<double> dnCI, dnCII, dnCIII, dnCIV, dnCV;
    std::vector<double> dxne, dxnH, dxnH2, dxnHi, dxnH2i, dxnH3i;
    std::vector<double> dxnHeI, dxnHeII, dxnHeIII;
    std::vector<double> dxnCI, dxnCII, dxnCIII, dxnCIV, dxnCV;

    void resize(int n) {
        dne.assign(n, 0.0);
        dnH.assign(n, 0.0);
        dnH2.assign(n, 0.0);
        dnHi.assign(n, 0.0);
        dnH2i.assign(n, 0.0);
        dnH3i.assign(n, 0.0);
        dnHeI.assign(n, 0.0);
        dnHeII.assign(n, 0.0);
        dnHeIII.assign(n, 0.0);
        dnCI.assign(n, 0.0);
        dnCII.assign(n, 0.0);
        dnCIII.assign(n, 0.0);
        dnCIV.assign(n, 0.0);
        dnCV.assign(n, 0.0);
        dxne.assign(n, 0.0);
        dxnH.assign(n, 0.0);
        dxnH2.assign(n, 0.0);
        dxnHi.assign(n, 0.0);
        dxnH2i.assign(n, 0.0);
        dxnH3i.assign(n, 0.0);
        dxnHeI.assign(n, 0.0);
        dxnHeII.assign(n, 0.0);
        dxnHeIII.assign(n, 0.0);
        dxnCI.assign(n, 0.0);
        dxnCII.assign(n, 0.0);
        dxnCIII.assign(n, 0.0);
        dxnCIV.assign(n, 0.0);
        dxnCV.assign(n, 0.0);
    }
};
struct dENER {
    std::vector<double> dEe, dEH, dEH2, dEHi, dEH2i, dEH3i;
    std::vector<double> dEHeI, dEHeII, dEHeIII;
    std::vector<double> dxEe, dxEH, dxEH2, dxEHi, dxEH2i, dxEH3i;
    std::vector<double> dxEHeI, dxEHeII, dxEHeIII;

    void resize(int n) {
        dEe.assign(n, 0.0);
        dEH.assign(n, 0.0);
        dEH2.assign(n, 0.0);
        dEHi.assign(n, 0.0);
        dEH2i.assign(n, 0.0);
        dEH3i.assign(n, 0.0);
        dEHeI.assign(n, 0.0);
        dEHeII.assign(n, 0.0);
        dEHeIII.assign(n, 0.0);
        dxEe.assign(n, 0.0);
        dxEH.assign(n, 0.0);
        dxEH2.assign(n, 0.0);
        dxEHi.assign(n, 0.0);
        dxEH2i.assign(n, 0.0);
        dxEH3i.assign(n, 0.0);
        dxEHeI.assign(n, 0.0);
        dxEHeII.assign(n, 0.0);
        dxEHeIII.assign(n, 0.0);
    }
};
struct CRATE {
    std::vector<double> nue, nuH, nuH2, nuHi, nuH2i, nuH3i;
    std::vector<double> nuHeI, nuHeII, nuHeIII;

    void resize(int n) {
        nue.assign(n, 0.0);
        nuH.assign(n, 0.0);
        nuH2.assign(n, 0.0);
        nuHi.assign(n, 0.0);
        nuH2i.assign(n, 0.0);
        nuH3i.assign(n, 0.0);
        nuHeI.assign(n, 0.0);
        nuHeII.assign(n, 0.0);
        nuHeIII.assign(n, 0.0);
    }
};
struct TAUP {
    std::vector<double> taupH, taupH2, taupHi, taupH2i, taupH3i;
    std::vector<double> taupHeI, taupHeII, taupHeIII;

    void resize(int n) {
        taupH.assign(n, 0.0);
        taupH2.assign(n, 0.0);
        taupHi.assign(n, 0.0);
        taupH2i.assign(n, 0.0);
        taupH3i.assign(n, 0.0);
        taupHeI.assign(n, 0.0);
        taupHeII.assign(n, 0.0);
        taupHeIII.assign(n, 0.0);
    }
};
struct POWER {
    std::vector<double> Pabs1;
    std::vector<double> Pabs2;
    std::vector<double> Pabs3;
    std::vector<double> Pabs4;
    std::vector<double> PTEST;

    void resize(int n) {
        Pabs1.assign(n, 0.0);
        Pabs2.assign(n, 0.0);
        Pabs3.assign(n, 0.0);
        Pabs4.assign(n, 0.0);
        PTEST.assign(n, 0.0);
    }
};

#endif // DATASTRUCTURES_H
