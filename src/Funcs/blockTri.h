#ifndef BLOCKTRI_H
#define BLOCKTRI_H

// Block-tridiagonal matrix with 2x2 blocks (cubic Hermite elements: value + slope per
// mesh point) and a direct block-LU (Thomas) solver. O(N), no fill-in, no iterations.

#include <Eigen/Sparse>
#include <vector>

struct BlockTri {
    int n = 0;
    std::vector<double> l, d, u; // 4 numbers per row i: (0,0) (0,1) (1,0) (1,1)

    void resize(int n_) {
        n = n_;
        l.assign(4 * n, 0.0);
        d.assign(4 * n, 0.0);
        u.assign(4 * n, 0.0);
    }
    void fromSparse(const Eigen::SparseMatrix<double, Eigen::RowMajor> &M);
    void mul(const double *__restrict x, double *__restrict y) const; // y = M x
};

// Diffusion / convection matrices for a coefficient profile c (same entries as before)
void assembleDiff(BlockTri &M, const std::vector<double> &c);
void assembleConv(BlockTri &M, const std::vector<double> &c);

struct BlockTriLU {
    int n = 0;
    std::vector<double> lh, di, uh;
    void factor(const BlockTri &T, const BlockTri *D, double sd, const BlockTri *V, double sv); // T + sd*D + sv*V
    template <int K>
    void solve(double *const (&b)[K]) const;
};

template <int K>
void BlockTriLU::solve(double *const (&b)[K]) const {
    double p0[K], p1[K];
    for (int k = 0; k < K; ++k) {
        p0[k] = b[k][0];
        p1[k] = b[k][1];
    }
    for (int i = 1; i < n; ++i) {
        const double *L = &lh[4 * i];
        for (int k = 0; k < K; ++k) {
            const double a0 = b[k][2 * i] - (L[0] * p0[k] + L[1] * p1[k]);
            const double a1 = b[k][2 * i + 1] - (L[2] * p0[k] + L[3] * p1[k]);
            b[k][2 * i] = p0[k] = a0;
            b[k][2 * i + 1] = p1[k] = a1;
        }
    }
    for (int k = 0; k < K; ++k) p0[k] = p1[k] = 0.0;
    for (int i = n - 1; i >= 0; --i) {
        const double *I = &di[4 * i], *U = &uh[4 * i];
        for (int k = 0; k < K; ++k) {
            const double y0 = b[k][2 * i], y1 = b[k][2 * i + 1];
            const double a0 = (I[0] * y0 + I[1] * y1) - (U[0] * p0[k] + U[1] * p1[k]);
            const double a1 = (I[2] * y0 + I[3] * y1) - (U[2] * p0[k] + U[3] * p1[k]);
            b[k][2 * i] = p0[k] = a0;
            b[k][2 * i + 1] = p1[k] = a1;
        }
    }
}

extern BlockTri Tb, Sb, Eb;          // constant mass / source matrices
extern BlockTri Dionb, Vionb;        // ions (shared by all ion species)
extern BlockTri DHb, DH2b, DHeb, DCb; // neutrals
extern BlockTriLU luIonN, luIonE;    // ions: density, energy (ions and electrons)

void blockTriInit();
// b <- (T + ...)^-1 [ T (c2*b - c3*b1) + c1*dt*Msrc*S ]
void rhsBDF2(Eigen::VectorXd &b, const Eigen::VectorXd &b1, const BlockTri &Msrc, const Eigen::VectorXd &S, double dt);

#endif
