#ifndef DATASTRUCTURES_H
#define DATASTRUCTURES_H

#include "simparam.h"
#include <vector>

// Radial profile, one value per mesh point
using Vec = std::vector<double>;

// Data structures: groups of profiles that are sized and cleared together
template <typename... V>
void clearAll(size_t n, V &...profiles) { (profiles.assign(n, 0.0), ...); }

struct DENS {
    Vec ne, nH, nH2, nHi, nH2i, nH3i,
        nHeI, nHeII, nHeIII, nCI, nCII, nCIII, nCIV, nCV,
        xne, xnH, xnH2, xnHi, xnH2i, xnH3i,
        xnHeI, xnHeII, xnHeIII, xnCI, xnCII, xnCIII, xnCIV, xnCV;
    void resize(int n) {
        clearAll(n, ne, nH, nH2, nHi, nH2i, nH3i,
                 nHeI, nHeII, nHeIII, nCI, nCII, nCIII, nCIV, nCV,
                 xne, xnH, xnH2, xnHi, xnH2i, xnH3i,
                 xnHeI, xnHeII, xnHeIII, xnCI, xnCII, xnCIII, xnCIV, xnCV);
    }
    void zero() { resize(ne.size()); }
};

struct ENER {
    Vec Ee, EH, EH2, EHi, EH2i, EH3i, EHeI, EHeII, EHeIII,
        xEe, xEH, xEH2, xEHi, xEH2i, xEH3i, xEHeI, xEHeII, xEHeIII;
    void resize(int n) {
        clearAll(n, Ee, EH, EH2, EHi, EH2i, EH3i, EHeI, EHeII, EHeIII,
                 xEe, xEH, xEH2, xEHi, xEH2i, xEH3i, xEHeI, xEHeII, xEHeIII);
    }
    void zero() { resize(Ee.size()); }
};

struct TEMP {
    Vec Te, TH, TH2, THi, TH2i, TH3i, THeI, THeII, THeIII;
    void resize(int n) {
        clearAll(n, Te, TH, TH2, THi, TH2i, TH3i, THeI, THeII, THeIII);
    }
    void zero() { resize(Te.size()); }
};

struct dDENS {
    Vec dne, dnH, dnH2, dnHi, dnH2i, dnH3i,
        dnHeI, dnHeII, dnHeIII, dnCI, dnCII, dnCIII, dnCIV, dnCV;
    void resize(int n) {
        clearAll(n, dne, dnH, dnH2, dnHi, dnH2i, dnH3i,
                 dnHeI, dnHeII, dnHeIII, dnCI, dnCII, dnCIII, dnCIV, dnCV);
    }
    void zero() { resize(dne.size()); }
};

struct dENER {
    Vec dEe, dEH, dEH2, dEHi, dEH2i, dEH3i, dEHeI, dEHeII, dEHeIII;
    void resize(int n) {
        clearAll(n, dEe, dEH, dEH2, dEHi, dEH2i, dEH3i, dEHeI, dEHeII, dEHeIII);
    }
    void zero() { resize(dEe.size()); }
};

struct CRATE {
    Vec nue, nuH, nuH2, nuHi, nuH2i, nuH3i, nuHeI, nuHeII, nuHeIII;
    void resize(int n) {
        clearAll(n, nue, nuH, nuH2, nuHi, nuH2i, nuH3i, nuHeI, nuHeII, nuHeIII);
    }
    void zero() { resize(nue.size()); }
};

struct TAUP {
    Vec taupH, taupH2, taupHi, taupH2i, taupH3i, taupHeI, taupHeII, taupHeIII;
    void resize(int n) {
        clearAll(n, taupH, taupH2, taupHi, taupH2i, taupH3i, taupHeI, taupHeII, taupHeIII);
    }
    void zero() { resize(taupH.size()); }
};

struct POWER {
    Vec Pabs1, Pabs2, Pabs3, Pabs4, PTEST;
    void resize(int n) {
        clearAll(n, Pabs1, Pabs2, Pabs3, Pabs4, PTEST);
    }
    void zero() { resize(Pabs1.size()); }
};

#endif // DATASTRUCTURES_H
