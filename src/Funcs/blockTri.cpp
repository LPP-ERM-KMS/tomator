#include "blockTri.h"
#include "../Vars/globalVariables.h"
#include "../Vars/positions.h"

BlockTri Tb, Sb;

void BlockTri::fromSparse(const Eigen::SparseMatrix<double, Eigen::RowMajor> &M) {
    resize(M.rows() / 2);
    for (int i = 0; i < n; ++i)
        for (int r = 0; r < 2; ++r)
            for (int c = 0; c < 2; ++c) {
                if (i > 0) l[4 * i + 2 * r + c] = M.coeff(2 * i + r, 2 * (i - 1) + c);
                d[4 * i + 2 * r + c] = M.coeff(2 * i + r, 2 * i + c);
                if (i < n - 1) u[4 * i + 2 * r + c] = M.coeff(2 * i + r, 2 * (i + 1) + c);
            }
}

void BlockTri::mul(const double *__restrict x, double *__restrict y) const {
    for (int i = 0; i < n; ++i) {
        const double *L = &l[4 * i], *D = &d[4 * i], *U = &u[4 * i];
        double y0 = D[0] * x[2 * i] + D[1] * x[2 * i + 1];
        double y1 = D[2] * x[2 * i] + D[3] * x[2 * i + 1];
        if (i > 0) {
            y0 += L[0] * x[2 * i - 2] + L[1] * x[2 * i - 1];
            y1 += L[2] * x[2 * i - 2] + L[3] * x[2 * i - 1];
        }
        if (i < n - 1) {
            y0 += U[0] * x[2 * i + 2] + U[1] * x[2 * i + 3];
            y1 += U[2] * x[2 * i + 2] + U[3] * x[2 * i + 3];
        }
        y[2 * i] = y0;
        y[2 * i + 1] = y1;
    }
}

// The slope column of the wall point is folded into its value column
void BlockTri::fixWallSlope(double in, double out) {
    auto fold = [](double *block, double slope) {
        for (int r = 0; r < 4; r += 2) {
            block[r] += slope * block[r + 1];
            block[r + 1] = 0.0;
        }
    };
    fold(&d[0], in);
    fold(&l[4], in);
    fold(&d[4 * (n - 1)], out);
    fold(&u[4 * (n - 2)], out);
}

BlockTri combine(double a, const BlockTri &A, double b, const BlockTri &B) {
    BlockTri C = A;
    for (int q = 0; q < 4 * C.n; ++q) {
        C.l[q] = a * A.l[q] + b * B.l[q];
        C.d[q] = a * A.d[q] + b * B.d[q];
        C.u[q] = a * A.u[q] + b * B.u[q];
    }
    return C;
}

// X in {D,V}: names of the coefficient arrays in positions.h
#define ASSEMBLE(X, x)                                                                                        \
    const int n = NMESHP;                                                                                     \
    if (M.n != n) M.resize(n);                                                                                \
    for (int i = 0; i < n; ++i) {                                                                             \
        double *L = &M.l[4 * i], *D = &M.d[4 * i], *U = &M.u[4 * i];                                          \
        const double cb = c[i];                                                                               \
        double d0 = 0.0, d1 = 0.0, d2 = 0.0, d3 = 0.0;                                                        \
        if (i > 0) {                                                                                          \
            const double ca = c[i - 1];                                                                       \
            d0 = X##Lfb##x##a[i] * ca + X##Lfb##x##b[i] * cb;                                                 \
            d1 = X##Ldfb##x##a[i] * ca + X##Ldfb##x##b[i] * cb;                                               \
            d2 = d##X##Lfb##x##a[i] * ca + d##X##Lfb##x##b[i] * cb;                                           \
            d3 = d##X##Ldfb##x##a[i] * ca + d##X##Ldfb##x##b[i] * cb;                                         \
            L[0] = X##Lfa##x##a[i] * ca + X##Lfa##x##b[i] * cb;                                               \
            L[1] = X##Ldfa##x##a[i] * ca + X##Ldfa##x##b[i] * cb;                                             \
            L[2] = d##X##Lfa##x##a[i] * ca + d##X##Lfa##x##b[i] * cb;                                         \
            L[3] = d##X##Ldfa##x##a[i] * ca + d##X##Ldfa##x##b[i] * cb;                                       \
        }                                                                                                     \
        if (i < n - 1) {                                                                                      \
            const double cc_ = c[i + 1];                                                                      \
            d0 += X##Rfb##x##c[i] * cc_ + X##Rfb##x##b[i] * cb;                                               \
            d1 += X##Rdfb##x##c[i] * cc_ + X##Rdfb##x##b[i] * cb;                                             \
            d2 += d##X##Rfb##x##c[i] * cc_ + d##X##Rfb##x##b[i] * cb;                                         \
            d3 += d##X##Rdfb##x##c[i] * cc_ + d##X##Rdfb##x##b[i] * cb;                                       \
            U[0] = X##Rfc##x##c[i] * cc_ + X##Rfc##x##b[i] * cb;                                              \
            U[1] = X##Rdfc##x##c[i] * cc_ + X##Rdfc##x##b[i] * cb;                                            \
            U[2] = d##X##Rfc##x##c[i] * cc_ + d##X##Rfc##x##b[i] * cb;                                        \
            U[3] = d##X##Rdfc##x##c[i] * cc_ + d##X##Rdfc##x##b[i] * cb;                                      \
        }                                                                                                     \
        D[0] = d0; D[1] = d1; D[2] = d2; D[3] = d3;                                                           \
    }

void assembleDiff(BlockTri &M, const std::vector<double> &c) { ASSEMBLE(D, b) }
void assembleConv(BlockTri &M, const std::vector<double> &c) { ASSEMBLE(V, v) }

void BlockTriLU::factor(const BlockTri &T, const BlockTri &K, double s) {
    n = T.n;
    lh.resize(4 * n);
    di.resize(4 * n);
    uh.resize(4 * n);
    double pi_[4] = {0, 0, 0, 0}, pu[4] = {0, 0, 0, 0};
    for (int i = 0; i < n; ++i) {
        double L[4], D[4], U[4];
        for (int k = 0; k < 4; ++k) {
            const int q = 4 * i + k;
            L[k] = T.l[q] + s * K.l[q];
            D[k] = T.d[q] + s * K.d[q];
            U[k] = T.u[q] + s * K.u[q];
        }
        double H[4] = {0, 0, 0, 0};
        if (i > 0) {
            H[0] = L[0] * pi_[0] + L[1] * pi_[2];
            H[1] = L[0] * pi_[1] + L[1] * pi_[3];
            H[2] = L[2] * pi_[0] + L[3] * pi_[2];
            H[3] = L[2] * pi_[1] + L[3] * pi_[3];
            D[0] -= H[0] * pu[0] + H[1] * pu[2];
            D[1] -= H[0] * pu[1] + H[1] * pu[3];
            D[2] -= H[2] * pu[0] + H[3] * pu[2];
            D[3] -= H[2] * pu[1] + H[3] * pu[3];
        }
        const double r = 1.0 / (D[0] * D[3] - D[1] * D[2]);
        const double I[4] = {D[3] * r, -D[1] * r, -D[2] * r, D[0] * r};
        for (int k = 0; k < 4; ++k) {
            lh[4 * i + k] = H[k];
            di[4 * i + k] = I[k];
            pi_[k] = I[k];
            pu[k] = U[k];
        }
        uh[4 * i + 0] = I[0] * U[0] + I[1] * U[2];
        uh[4 * i + 1] = I[0] * U[1] + I[1] * U[3];
        uh[4 * i + 2] = I[2] * U[0] + I[3] * U[2];
        uh[4 * i + 3] = I[2] * U[1] + I[3] * U[3];
    }
}

void BlockTriLU::solve(double *b) const {
    for (int i = 1; i < n; ++i) {
        const double *L = &lh[4 * i], *p = &b[2 * i - 2];
        b[2 * i] -= L[0] * p[0] + L[1] * p[1];
        b[2 * i + 1] -= L[2] * p[0] + L[3] * p[1];
    }
    double p0 = 0.0, p1 = 0.0;
    for (int i = n - 1; i >= 0; --i) {
        const double *I = &di[4 * i], *U = &uh[4 * i];
        const double y0 = b[2 * i], y1 = b[2 * i + 1];
        const double x0 = (I[0] * y0 + I[1] * y1) - (U[0] * p0 + U[1] * p1);
        const double x1 = (I[2] * y0 + I[3] * y1) - (U[2] * p0 + U[3] * p1);
        b[2 * i] = p0 = x0;
        b[2 * i + 1] = p1 = x1;
    }
}

void blockTriInit() {
    Tb.fromSparse(Ts);
    Sb.fromSparse(Ss);
}
