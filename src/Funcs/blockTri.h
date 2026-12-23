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
    // Impose slope = in*value at the first and slope = out*value at the last point
    void fixWallSlope(double in, double out);
};
BlockTri combine(double a, const BlockTri &A, double b, const BlockTri &B); // a*A + b*B

// Diffusion / convection matrices for a coefficient profile c (same entries as before)
void assembleDiff(BlockTri &M, const std::vector<double> &c);
void assembleConv(BlockTri &M, const std::vector<double> &c);

struct BlockTriLU {
    int n = 0;
    std::vector<double> lh, di, uh;
    void factor(const BlockTri &T, const BlockTri &K, double s); // T + s*K
    void solve(double *b) const;                                  // b is replaced by the solution
};

extern BlockTri Tb, Sb; // constant mass and source matrices

void blockTriInit();

#endif
