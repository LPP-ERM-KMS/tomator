#ifndef DATASTRUCTURES_H
#define DATASTRUCTURES_H

#include "simparam.h"
#include <algorithm>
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
    void zero() {
        std::fill(ne.begin(), ne.end(), 0.0);
        std::fill(nH.begin(), nH.end(), 0.0);
        std::fill(nH2.begin(), nH2.end(), 0.0);
        std::fill(nHi.begin(), nHi.end(), 0.0);
        std::fill(nH2i.begin(), nH2i.end(), 0.0);
        std::fill(nH3i.begin(), nH3i.end(), 0.0);
        std::fill(nHeI.begin(), nHeI.end(), 0.0);
        std::fill(nHeII.begin(), nHeII.end(), 0.0);
        std::fill(nHeIII.begin(), nHeIII.end(), 0.0);
        std::fill(nCI.begin(), nCI.end(), 0.0);
        std::fill(nCII.begin(), nCII.end(), 0.0);
        std::fill(nCIII.begin(), nCIII.end(), 0.0);
        std::fill(nCIV.begin(), nCIV.end(), 0.0);
        std::fill(nCV.begin(), nCV.end(), 0.0);
        std::fill(xne.begin(), xne.end(), 0.0);
        std::fill(xnH.begin(), xnH.end(), 0.0);
        std::fill(xnH2.begin(), xnH2.end(), 0.0);
        std::fill(xnHi.begin(), xnHi.end(), 0.0);
        std::fill(xnH2i.begin(), xnH2i.end(), 0.0);
        std::fill(xnH3i.begin(), xnH3i.end(), 0.0);
        std::fill(xnHeI.begin(), xnHeI.end(), 0.0);
        std::fill(xnHeII.begin(), xnHeII.end(), 0.0);
        std::fill(xnHeIII.begin(), xnHeIII.end(), 0.0);
        std::fill(xnCI.begin(), xnCI.end(), 0.0);
        std::fill(xnCII.begin(), xnCII.end(), 0.0);
        std::fill(xnCIII.begin(), xnCIII.end(), 0.0);
        std::fill(xnCIV.begin(), xnCIV.end(), 0.0);
        std::fill(xnCV.begin(), xnCV.end(), 0.0);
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
    void zero() {
        std::fill(Ee.begin(), Ee.end(), 0.0);
        std::fill(EH.begin(), EH.end(), 0.0);
        std::fill(EH2.begin(), EH2.end(), 0.0);
        std::fill(EHi.begin(), EHi.end(), 0.0);
        std::fill(EH2i.begin(), EH2i.end(), 0.0);
        std::fill(EH3i.begin(), EH3i.end(), 0.0);
        std::fill(EHeI.begin(), EHeI.end(), 0.0);
        std::fill(EHeII.begin(), EHeII.end(), 0.0);
        std::fill(EHeIII.begin(), EHeIII.end(), 0.0);
        std::fill(xEe.begin(), xEe.end(), 0.0);
        std::fill(xEH.begin(), xEH.end(), 0.0);
        std::fill(xEH2.begin(), xEH2.end(), 0.0);
        std::fill(xEHi.begin(), xEHi.end(), 0.0);
        std::fill(xEH2i.begin(), xEH2i.end(), 0.0);
        std::fill(xEH3i.begin(), xEH3i.end(), 0.0);
        std::fill(xEHeI.begin(), xEHeI.end(), 0.0);
        std::fill(xEHeII.begin(), xEHeII.end(), 0.0);
        std::fill(xEHeIII.begin(), xEHeIII.end(), 0.0);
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
    void zero() {
        std::fill(Te.begin(), Te.end(), 0.0);
        std::fill(TH.begin(), TH.end(), 0.0);
        std::fill(TH2.begin(), TH2.end(), 0.0);
        std::fill(THi.begin(), THi.end(), 0.0);
        std::fill(TH2i.begin(), TH2i.end(), 0.0);
        std::fill(TH3i.begin(), TH3i.end(), 0.0);
        std::fill(THeI.begin(), THeI.end(), 0.0);
        std::fill(THeII.begin(), THeII.end(), 0.0);
        std::fill(THeIII.begin(), THeIII.end(), 0.0);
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
    void zero() {
        std::fill(dne.begin(), dne.end(), 0.0);
        std::fill(dnH.begin(), dnH.end(), 0.0);
        std::fill(dnH2.begin(), dnH2.end(), 0.0);
        std::fill(dnHi.begin(), dnHi.end(), 0.0);
        std::fill(dnH2i.begin(), dnH2i.end(), 0.0);
        std::fill(dnH3i.begin(), dnH3i.end(), 0.0);
        std::fill(dnHeI.begin(), dnHeI.end(), 0.0);
        std::fill(dnHeII.begin(), dnHeII.end(), 0.0);
        std::fill(dnHeIII.begin(), dnHeIII.end(), 0.0);
        std::fill(dnCI.begin(), dnCI.end(), 0.0);
        std::fill(dnCII.begin(), dnCII.end(), 0.0);
        std::fill(dnCIII.begin(), dnCIII.end(), 0.0);
        std::fill(dnCIV.begin(), dnCIV.end(), 0.0);
        std::fill(dnCV.begin(), dnCV.end(), 0.0);
        std::fill(dxne.begin(), dxne.end(), 0.0);
        std::fill(dxnH.begin(), dxnH.end(), 0.0);
        std::fill(dxnH2.begin(), dxnH2.end(), 0.0);
        std::fill(dxnHi.begin(), dxnHi.end(), 0.0);
        std::fill(dxnH2i.begin(), dxnH2i.end(), 0.0);
        std::fill(dxnH3i.begin(), dxnH3i.end(), 0.0);
        std::fill(dxnHeI.begin(), dxnHeI.end(), 0.0);
        std::fill(dxnHeII.begin(), dxnHeII.end(), 0.0);
        std::fill(dxnHeIII.begin(), dxnHeIII.end(), 0.0);
        std::fill(dxnCI.begin(), dxnCI.end(), 0.0);
        std::fill(dxnCII.begin(), dxnCII.end(), 0.0);
        std::fill(dxnCIII.begin(), dxnCIII.end(), 0.0);
        std::fill(dxnCIV.begin(), dxnCIV.end(), 0.0);
        std::fill(dxnCV.begin(), dxnCV.end(), 0.0);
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
    void zero() {
        std::fill(dEe.begin(), dEe.end(), 0.0);
        std::fill(dEH.begin(), dEH.end(), 0.0);
        std::fill(dEH2.begin(), dEH2.end(), 0.0);
        std::fill(dEHi.begin(), dEHi.end(), 0.0);
        std::fill(dEH2i.begin(), dEH2i.end(), 0.0);
        std::fill(dEH3i.begin(), dEH3i.end(), 0.0);
        std::fill(dEHeI.begin(), dEHeI.end(), 0.0);
        std::fill(dEHeII.begin(), dEHeII.end(), 0.0);
        std::fill(dEHeIII.begin(), dEHeIII.end(), 0.0);
        std::fill(dxEe.begin(), dxEe.end(), 0.0);
        std::fill(dxEH.begin(), dxEH.end(), 0.0);
        std::fill(dxEH2.begin(), dxEH2.end(), 0.0);
        std::fill(dxEHi.begin(), dxEHi.end(), 0.0);
        std::fill(dxEH2i.begin(), dxEH2i.end(), 0.0);
        std::fill(dxEH3i.begin(), dxEH3i.end(), 0.0);
        std::fill(dxEHeI.begin(), dxEHeI.end(), 0.0);
        std::fill(dxEHeII.begin(), dxEHeII.end(), 0.0);
        std::fill(dxEHeIII.begin(), dxEHeIII.end(), 0.0);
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
    void zero() {
        std::fill(nue.begin(), nue.end(), 0.0);
        std::fill(nuH.begin(), nuH.end(), 0.0);
        std::fill(nuH2.begin(), nuH2.end(), 0.0);
        std::fill(nuHi.begin(), nuHi.end(), 0.0);
        std::fill(nuH2i.begin(), nuH2i.end(), 0.0);
        std::fill(nuH3i.begin(), nuH3i.end(), 0.0);
        std::fill(nuHeI.begin(), nuHeI.end(), 0.0);
        std::fill(nuHeII.begin(), nuHeII.end(), 0.0);
        std::fill(nuHeIII.begin(), nuHeIII.end(), 0.0);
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
    void zero() {
        std::fill(taupH.begin(), taupH.end(), 0.0);
        std::fill(taupH2.begin(), taupH2.end(), 0.0);
        std::fill(taupHi.begin(), taupHi.end(), 0.0);
        std::fill(taupH2i.begin(), taupH2i.end(), 0.0);
        std::fill(taupH3i.begin(), taupH3i.end(), 0.0);
        std::fill(taupHeI.begin(), taupHeI.end(), 0.0);
        std::fill(taupHeII.begin(), taupHeII.end(), 0.0);
        std::fill(taupHeIII.begin(), taupHeIII.end(), 0.0);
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
    void zero() {
        std::fill(Pabs1.begin(), Pabs1.end(), 0.0);
        std::fill(Pabs2.begin(), Pabs2.end(), 0.0);
        std::fill(Pabs3.begin(), Pabs3.end(), 0.0);
        std::fill(Pabs4.begin(), Pabs4.end(), 0.0);
        std::fill(PTEST.begin(), PTEST.end(), 0.0);
    }
};

#endif // DATASTRUCTURES_H
