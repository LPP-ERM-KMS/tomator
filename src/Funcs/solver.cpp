#include "solver.h"
#include "blockTri.h"
#include "functions.h"
#include "../Vars/species.h"
#include <numeric>

// Slope divided by value at the inner and outer wall
struct Wall {
    double in, out;
};

// One BDF2 step of dy/dt = K y + S for a profile y with slope xy; y1, xy1 are the previous step.
// The wall condition is applied to the new y, so it does not limit the time step.
// Only the values are returned: timeStep() rebuilds the slopes from them.
static Vec advance(const Vec &y, const Vec &xy, const Vec &y1, const Vec &xy1, const Vec &S, BlockTri K,
                   const Wall *wall = nullptr, const BlockTri &sourceMatrix = Tb) {
    const int n = 2 * NMESHP;
    const double k = coef1 * dtnew;
    Vec old(n), source(n, 0.0), rhs(n), Msource(n), result(NMESHP);
    for (int im = 0; im < NMESHP; ++im) {
        old[2 * im] = coef2 * y[im] - coef3 * y1[im];
        old[2 * im + 1] = coef2 * xy[im] - coef3 * xy1[im];
        source[2 * im] = k * S[im];
    }
    if (wall) {
        old[1] = wall->in * old[0];
        old[n - 1] = wall->out * old[n - 2];
        K.fixWallSlope(wall->in, wall->out);
    }
    Tb.mul(old.data(), rhs.data());
    sourceMatrix.mul(source.data(), Msource.data());
    for (int i = 0; i < n; ++i) rhs[i] += Msource[i];

    static BlockTriLU lu;
    lu.factor(Tb, K, -k); // T - k*K
    lu.solve(rhs.data());
    for (int im = 0; im < NMESHP; ++im) result[im] = rhs[2 * im];
    return result;
}

static void setRate(Vec &rate, const Vec &next, const Vec &now) {
    for (int im = 0; im < NMESHP; ++im) rate[im] = (next[im] - now[im]) / dtnew;
}

// Energy after transport, not below the wall temperature
static void setEnergyRate(const Species &s, const Vec &n, Vec E) {
    for (int im = 0; im < NMESHP; ++im) E[im] = std::max(E[im], ENERGY_FACTOR * n[im] * Ta0);
    setRate(*s.dE, E, *s.E);
}

// Replace the diffusion coefficient behind the limiters by its mean there
static void flattenEdges(Vec &c) {
    const int e = NMESHP - 1;
    int in = 1, out = 1; // number of points behind the inner and outer limiter
    while (aR[in] < lHFS) ++in;
    while (aR[e - out] > lLFS) ++out;
    if (in > 1) std::fill_n(c.begin(), in, std::accumulate(&c[1], &c[in], 0.0) / (in - 1));
    if (out > 1) std::fill_n(c.end() - out, out, std::accumulate(&c[e - out + 1], &c[e], 0.0) / (out - 1));
}

// H, H2, He, C
static void neutralTransport(const Species &s) {
    const int e = NMESHP - 1;
    Vec D(NMESHP), vth(NMESHP);
    for (int im = 0; im < NMESHP; ++im) {
        const double T = s.T ? (*s.T)[im] : 0.1;
        const double nu = s.nu ? (*s.nu)[im] : 0.33 * (colrate.nuHeI[im] + colrate.nuH[im] + colrate.nuH2[im]);
        vth[im] = sqrt((kb * T * 11600.0) / (s.m * ma)) * 100.0;
        D[im] = (bDfix_neutr && s.E) ? Dfix_neut : vth[im] / 3.0 / (std::max(nu, 1.0e3) / vth[im] + 2.0 / a);
    }
    if (s.n == &nr.nH) DH = D; // DH and DH2 are printed in the log
    if (s.n == &nr.nH2) DH2 = D;
    if (!btranspneut) return;

    static BlockTri K;
    assembleDiff(K, D);
    // H is lost at the wall unless it is reflected
    const Wall loss = {0.5 * vth[0] / D[0], -0.5 * vth[e] / D[e]};
    const Wall wallN = {loss.in * (1.0 - RH), loss.out * (1.0 - RH)};
    const Wall wallE = {gEdn * loss.in * (1.0 - REH), gEdn * loss.out * (1.0 - REH)};
    const bool isH = s.n == &nr.nH;

    Vec n = advance(*s.n, *s.xn, *s.n1, *s.xn1, *s.Sn, K, isH ? &wallN : nullptr);
    if (s.E) {
        Vec E = advance(*s.E, *s.xE, *s.E1, *s.xE1, *s.SE, combine(gEdn, K, 0.0, K), isH ? &wallE : nullptr);
        if (s.nwall) { // gas flows in at Ta0, or out at its own temperature, until the density is that of the gas supply
            for (int im : {0, e}) {
                const double dn = *s.nwall - n[im];
                E[im] = dn > 0.0 ? E[im] + ENERGY_FACTOR * Ta0 * dn : E[im] / n[im] * *s.nwall;
                n[im] = *s.nwall;
            }
        }
        setEnergyRate(s, n, E);
    }
    setRate(*s.dn, n, *s.n);
}

// 1 / decay length of the ion density behind the limiters: parallel loss at the sound speed against radial diffusion
static double ionWallSlope(const Species &s, int im, double T) {
    const double n = (*s.n)[im], ne = nr.ne[im];
    const double connection = 0.66 * 2.0 * pi * aR[im] / nlimiters;
    const double sound = 9.79e5 * sqrt(s.z / s.m * (Tr.Te[im] + n / ne * T));
    return 1.0 / sqrt(Dion[im] * connection / (sound * ndamp(ne) * ndamp(n)));
}

// Ions and the electrons that move with them, which are added to ne and Ee
static void ionTransport(const Species &s, const BlockTri &Kn, const BlockTri &KE, Vec &ne, Vec &Ee) {
    const int e = NMESHP - 1;
    auto T = [&](int im) { return s.T ? (*s.T)[im] : 3.0; }; // carbon: 3 eV
    auto slopeN = [&](int im) { return fixBCs ? 1.0 / lam_dec_length_ions : ionWallSlope(s, im, T(im)); };
    auto slopeE = [&](int im) { return fixBCs ? 1.0 / lam_dec_length_energy : slopeN(im) * sqrt(gEe / gEd); };
    const Wall wallEe = {slopeE(0), -slopeE(e)};
    const Wall wallE = {T(0) > 0.1 ? wallEe.in : 0.0, T(e) > 0.1 ? wallEe.out : 0.0}; // no loss at the minimum
    const Wall wallN = {(*s.n)[0] > nevac ? slopeN(0) : 0.0, (*s.n)[e] > nevac ? -slopeN(e) : 0.0};

    // Share of the electrons that belongs to these ions
    Vec f(NMESHP), f1(NMESHP);
    for (int im = 0; im < NMESHP; ++im) {
        f[im] = s.z * (*s.n)[im] / nr.ne[im];
        f1[im] = s.z * (*s.n1)[im] / nr1.ne[im];
    }
    auto times = [](Vec v, const Vec &share) {
        for (int im = 0; im < NMESHP; ++im) v[im] *= share[im];
        return v;
    };
    const Vec n = advance(*s.n, *s.xn, *s.n1, *s.xn1, *s.Sn, Kn, &wallN);
    const Vec Eshare = advance(times(Er.Ee, f), times(Er.xEe, f), times(Er1.Ee, f1), times(Er1.xEe, f1),
                               times(dEr.dEe, f), KE, &wallEe, Sb);
    for (int im = 0; im < NMESHP; ++im) {
        if (!std::isfinite(n[im])) {
            cout << "\033[1;31m[Error]: ion density is not finite at im = " << im << "\033[0m" << endl;
            exit(EXIT_FAILURE);
        }
        ne[im] += s.z * n[im];
        Ee[im] += Eshare[im];
    }
    setRate(*s.dn, n, *s.n);
    if (s.E) setEnergyRate(s, n, advance(*s.E, *s.xE, *s.E1, *s.xE1, *s.SE, KE, &wallE));
}

void solverAb_x() {
    static BlockTri D, V;
    flattenEdges(Dion);
    assembleDiff(D, Dion);
    assembleConv(V, Vion);
    const BlockTri Kn = combine(1.0, D, -1.0, V), KE = combine(gEd, D, -gEv, V);

    Vec ne(NMESHP, 0.0), Ee(NMESHP, 0.0);
    for (const Species &s : species()) {
        if (s.z > 0 && btranspions) ionTransport(s, Kn, KE, ne, Ee);
        if (s.z == 0) neutralTransport(s);
    }
    if (btranspions) {
        setRate(dnr_cn.dne, ne, nr.ne);
        setRate(dEr_cn.dEe, Ee, Er.Ee);
    }
}
