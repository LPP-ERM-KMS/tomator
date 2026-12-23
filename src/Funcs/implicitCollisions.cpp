#include "implicitCollisions.h"
#include "collisions.h"
#include "../Vars/species.h"
#include <Eigen/Dense>

using Matrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 23, 23>; // at most 14 densities + 9 energies
static std::vector<Matrix> J; // one per mesh point

struct Field {
    Vec *y, *source, *rate;
};
static std::vector<Field> fields() {
    std::vector<Field> f;
    for (const Species &s : species()) {
        f.push_back({s.n, s.Sn, s.dn});
        if (s.E) f.push_back({s.E, s.SE, s.dE});
    }
    return f;
}

void collisionSources() {
    for (const Species &s : species())
        if (s.E)
            for (int im = 0; im < NMESHP; ++im) (*s.T)[im] = (*s.E)[im] / (ENERGY_FACTOR * (*s.n)[im]);
    dnr.zero();
    dEr.zero();
    colrate.zero();
    colrateRF.zero();
    if (bcoll) collisions(); // present in file collisions.cpp
    for (const Species &s : species())
        if (s.E)
            for (double &source : *s.SE) source *= ENERGY_FACTOR;
}

// Finite differences. Mesh points do not influence each other, so all are perturbed at once.
void collisionJacobian() {
    const std::vector<Field> f = fields();
    const int nf = f.size();
    J.assign(NMESHP, Matrix(nf, nf));
    collisionSources();
    std::vector<Vec> S0;
    for (const Field &g : f) S0.push_back(*g.source);
    for (int c = 0; c < nf; ++c) {
        const Vec y0 = *f[c].y;
        for (double &y : *f[c].y) y *= 1.0 + 1e-6;
        collisionSources();
        for (int im = 0; im < NMESHP; ++im)
            for (int r = 0; r < nf; ++r) J[im](r, c) = ((*f[r].source)[im] - S0[r][im]) / ((*f[c].y)[im] - y0[im]);
        *f[c].y = y0;
    }
}

// (1 - coef1*dt*J) rate_new = rate
void implicitCollisions() {
    const std::vector<Field> f = fields();
    const int nf = f.size();
    #pragma omp parallel for
    for (int im = 0; im < NMESHP; ++im) {
        Eigen::Matrix<double, Eigen::Dynamic, 1, 0, 23, 1> rate(nf);
        for (int r = 0; r < nf; ++r) rate[r] = (*f[r].rate)[im];
        rate = (Matrix::Identity(nf, nf) - coef1 * dtnew * J[im]).partialPivLu().solve(rate).eval();
        for (int r = 0; r < nf; ++r) (*f[r].rate)[im] = rate[r];
    }
}
