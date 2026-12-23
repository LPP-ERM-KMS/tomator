#include "species.h"

#define DENSITY(X) &nr.n##X, &nr.xn##X, &nr1.n##X, &nr1.xn##X, &dnr.dn##X, &dnr_cn.dn##X
#define ENERGY(X) &Er.E##X, &Er.xE##X, &Er1.E##X, &Er1.xE##X, &dEr.dE##X, &dEr_cn.dE##X
#define NO_ENERGY nullptr, nullptr, nullptr, nullptr, nullptr, nullptr
#define PLASMA(z, m, X) {z, m, nullptr, 0.1, 1e3, &Tr.T##X, &colrate.nu##X, DENSITY(X), ENERGY(X)}
#define GAS(m, X, nwall) {0, m, &nwall, Ta0, 1e300, &Tr.T##X, &colrate.nu##X, DENSITY(X), ENERGY(X)}
#define CARBON(z, X) {z, 12, nullptr, 0.0, 0.0, nullptr, nullptr, DENSITY(X), NO_ENERGY}

const std::vector<Species> &species() {
    static const std::vector<Species> all = [] {
        std::vector<Species> s = {
            PLASMA(-1, 0, e),
            PLASMA(0, 1, H), GAS(2, H2, nH20), PLASMA(1, 1, Hi), PLASMA(1, 2, H2i), PLASMA(1, 3, H3i),
            GAS(4, HeI, nHeI0), PLASMA(1, 4, HeII), PLASMA(2, 4, HeIII),
        };
        if (bimpur) s.insert(s.end(), {CARBON(0, CI), CARBON(1, CII), CARBON(2, CIII), CARBON(3, CIV), CARBON(4, CV)});
        return s;
    }();
    return all;
}
