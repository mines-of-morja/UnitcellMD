// Virial of one frame split by species pair and by term. Written for velcheck-inputs; own code, shares nothing with engine or bridge.
//   gcc -O3 -march=native -ffast-math -shared -fPIC -o libstress.so stress.c -lm
// Molecular virial: R x F with R the vector between the molecules' centres of mass, in the image of the atom pair. Atomic virial (d x F) beside it for the check.
// Atoms are sorted by species (first[s]..first[s+1]) and molecules are contiguous. Units nm, kJ/mol, e.
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define KE 138.93545764438198
#define NB 8192
static const int A[6] = {0, 1, 2, 0, 0, 1}, B[6] = {0, 1, 2, 1, 2, 2};

// out_mol, out_at: [npair][4][6], terms: r^-12, r^-6, Coulomb direct, Coulomb reciprocal; pair index p(a<=b) = a*ns - a*(a-1)/2 + b - a
void split(int n, int ns, const int *first, const int *mol, const double *x, const double *u, const double *q, const int *t, int nt, const double *c12,
           const double *c6, double L, double rc, double al, int kmax, double *out_mol, double *out_at)
{
    static __thread double dx[NB], dy[NB], dz[NB], ux[NB], uy[NB], uz[NB], qq[NB], a12[NB], a6[NB];
    const double iL = 1 / L, rc2 = rc * rc, V = L * L * L;
    int np = ns * (ns + 1) / 2;
    memset(out_mol, 0, sizeof(double) * np * 24);
    memset(out_at, 0, sizeof(double) * np * 24);
    double *X = __builtin_malloc(sizeof(double) * n * 3);
    for (int i = 0; i < n; i++)
        for (int c = 0; c < 3; c++) X[c * n + i] = x[3 * i + c];
    for (int a = 0; a < ns; a++)
        for (int b = a; b < ns; b++) {
            int p = a * ns - a * (a - 1) / 2 + b - a;
            double wm[3][6] = {{0}}, wa[3][6] = {{0}};
            for (int i = first[a]; i < first[a + 1]; i++) {
                int j0 = first[b], m = 0;
                if (a == b)
                    for (j0 = i + 1; j0 < first[b + 1] && mol[j0] == mol[i]; j0++) {}
                double r2v[NB];
                int len = first[b + 1] - j0;
                const double *xj = X + j0, *yj = X + n + j0, *zj = X + 2 * n + j0;
                double xi = x[3 * i], yi = x[3 * i + 1], zi = x[3 * i + 2];
                for (int k = 0; k < len; k++) {
                    double ex = xi - xj[k], ey = yi - yj[k], ez = zi - zj[k];
                    ex -= L * rint(ex * iL), ey -= L * rint(ey * iL), ez -= L * rint(ez * iL);
                    r2v[k] = ex * ex + ey * ey + ez * ez;
                }
                for (int k = 0; k < len; k++)
                    if (r2v[k] < rc2) {
                        int j = j0 + k;
                        double ex = xi - xj[k], ey = yi - yj[k], ez = zi - zj[k];
                        dx[m] = ex - L * rint(ex * iL), dy[m] = ey - L * rint(ey * iL), dz[m] = ez - L * rint(ez * iL);
                        ux[m] = u[3 * i] - u[3 * j], uy[m] = u[3 * i + 1] - u[3 * j + 1], uz[m] = u[3 * i + 2] - u[3 * j + 2];
                        qq[m] = q[j], a12[m] = c12[t[i] * nt + t[j]], a6[m] = c6[t[i] * nt + t[j]];
                        m++;
                    }
                double s[3][12] = {{0}};
                const double qi = KE * q[i], g = 2 * al / sqrt(M_PI);
#pragma GCC ivdep
                for (int k = 0; k < m; k++) {
                    double r2 = dx[k] * dx[k] + dy[k] * dy[k] + dz[k] * dz[k], i2 = 1 / r2, r = sqrt(r2), i6 = i2 * i2 * i2;
                    double y = al * r, e = exp(-y * y), w = 1 / (1 + 0.3275911 * y);  // erfc: Abramowitz & Stegun 7.1.26, 1.5e-7
                    double erfc_ = e * w * (0.254829592 + w * (-0.284496736 + w * (1.421413741 + w * (-1.453152027 + w * 1.061405429))));
                    double f0 = 12 * a12[k] * i6 * i6 * i2, f1 = -6 * a6[k] * i6 * i2, f2 = qi * qq[k] * (erfc_ / r + g * e) * i2;
                    double X_ = dx[k], Y_ = dy[k], Z_ = dz[k], P_ = X_ - ux[k], Q_ = Y_ - uy[k], R_ = Z_ - uz[k];
                    double h[12] = {P_ * X_, Q_ * Y_, R_ * Z_, .5 * (P_ * Y_ + Q_ * X_), .5 * (P_ * Z_ + R_ * X_), .5 * (Q_ * Z_ + R_ * Y_),
                                    X_ * X_, Y_ * Y_, Z_ * Z_, X_ * Y_, X_ * Z_, Y_ * Z_};
                    for (int c = 0; c < 12; c++) s[0][c] += f0 * h[c], s[1][c] += f1 * h[c], s[2][c] += f2 * h[c];
                }
                for (int z = 0; z < 3; z++)
                    for (int c = 0; c < 6; c++) wm[z][c] += s[z][c], wa[z][c] += s[z][c + 6];
            }
            for (int z = 0; z < 3; z++)
                for (int c = 0; c < 6; c++) out_mol[p * 24 + z * 6 + c] = wm[z][c], out_at[p * 24 + z * 6 + c] = wa[z][c];
        }
    // reciprocal part: S_a = sum q exp(ikr), D_a = sum q u exp(ikr); half space
    double *cr = __builtin_malloc(sizeof(double) * n * 3 * (kmax + 1) * 2), *pr = __builtin_malloc(sizeof(double) * n * 4);
    double *ci = cr + (size_t)n * 3 * (kmax + 1), *pi = pr + n, *fr = pr + 2 * n, *fi = pr + 3 * n;
    double k0 = 2 * M_PI / L;
    for (int c = 0; c < 3; c++)
        for (int h = 0; h <= kmax; h++)
            for (int i = 0; i < n; i++) {
                double y = k0 * h * X[c * n + i];
                cr[(c * (kmax + 1) + h) * (size_t)n + i] = cos(y), ci[(c * (kmax + 1) + h) * (size_t)n + i] = sin(y);
            }
    for (int h = 0; h <= kmax; h++)
        for (int k = (h ? -kmax : 0); k <= kmax; k++) {
            if (h * h + k * k > kmax * kmax) continue;
            const double *ar = cr + (size_t)n * h, *ai = ci + (size_t)n * h;
            const double *br = cr + (size_t)n * (kmax + 1 + abs(k)), *bi = ci + (size_t)n * (kmax + 1 + abs(k));
            double sk = k < 0 ? -1 : 1;
            for (int i = 0; i < n; i++) pr[i] = q[i] * (ar[i] * br[i] - sk * ai[i] * bi[i]), pi[i] = q[i] * (ar[i] * sk * bi[i] + ai[i] * br[i]);
            for (int l = (h || k ? -kmax : 1); l <= kmax; l++) {
                int n2 = h * h + k * k + l * l;
                if (n2 > kmax * kmax) continue;
                const double *gr = cr + (size_t)n * (2 * (kmax + 1) + abs(l)), *gi = ci + (size_t)n * (2 * (kmax + 1) + abs(l));
                double sl = l < 0 ? -1 : 1, K[3] = {k0 * h, k0 * k, k0 * l}, k2 = k0 * k0 * n2, pre = KE * 4 * M_PI / V * exp(-k2 / 4 / al / al) / k2;
                for (int i = 0; i < n; i++) fr[i] = pr[i] * gr[i] - sl * pi[i] * gi[i], fi[i] = pr[i] * sl * gi[i] + pi[i] * gr[i];
                double S[16][8] = {{0}};
                for (int a = 0; a < ns; a++) {
                    double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, s5 = 0, s6 = 0, s7 = 0;
                    for (int i = first[a]; i < first[a + 1]; i++) {
                        s0 += fr[i], s1 += fi[i];
                        s2 += fr[i] * u[3 * i], s3 += fi[i] * u[3 * i];
                        s4 += fr[i] * u[3 * i + 1], s5 += fi[i] * u[3 * i + 1];
                        s6 += fr[i] * u[3 * i + 2], s7 += fi[i] * u[3 * i + 2];
                    }
                    double v[8] = {s0, s1, s2, s3, s4, s5, s6, s7};
                    memcpy(S[a], v, sizeof v);
                }
                for (int a = 0, p = 0; a < ns; a++)
                    for (int b = a; b < ns; b++, p++) {
                        double C = (a == b ? 1 : 2) * (S[a][0] * S[b][0] + S[a][1] * S[b][1]);
                        for (int c = 0; c < 6; c++) {
                            int i = A[c], j = B[c];
                            double at = pre * C * ((i == j) - 2 * K[i] * K[j] * (1 / k2 + 1 / (4 * al * al)));
#define IM(a, i, b) (S[a][3 + 2 * (i)] * S[b][0] - S[a][2 + 2 * (i)] * S[b][1])
                            double d = IM(a, i, b) * K[j] + IM(a, j, b) * K[i];
                            if (a != b) d += IM(b, i, a) * K[j] + IM(b, j, a) * K[i];
                            out_at[p * 24 + 18 + c] += at;
                            out_mol[p * 24 + 18 + c] += at - pre * d;  // 2 pre k_j Im(D_i S*), symmetrized
                        }
                    }
            }
        }
    __builtin_free(X), __builtin_free(cr), __builtin_free(pr);
}
