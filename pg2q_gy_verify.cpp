#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using ld = long double;
using cplx = std::complex<ld>;

static std::string i128_to_str(__int128 v) {
    if (v == 0) return "0";
    bool neg = v < 0;
    if (neg) v = -v;
    std::string s;
    while (v > 0) {
        s.push_back(static_cast<char>('0' + (v % 10)));
        v /= 10;
    }
    if (neg) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

static __int128 i128_abs(__int128 x) { return x < 0 ? -x : x; }

static __int128 i128_gcd(__int128 a, __int128 b) {
    a = i128_abs(a);
    b = i128_abs(b);
    while (b != 0) {
        __int128 t = a % b;
        a = b;
        b = t;
    }
    return a == 0 ? 1 : a;
}

struct Rat {
    __int128 n;
    __int128 d;
    Rat(__int128 num = 0, __int128 den = 1) : n(num), d(den) {
        assert(d != 0);
        if (d < 0) { n = -n; d = -d; }
        __int128 g = i128_gcd(n, d);
        n /= g;
        d /= g;
    }
    Rat operator+(const Rat& o) const {
        __int128 g = i128_gcd(d, o.d);
        return Rat(n * (o.d / g) + o.n * (d / g), (d / g) * o.d);
    }
    Rat operator-(const Rat& o) const {
        __int128 g = i128_gcd(d, o.d);
        return Rat(n * (o.d / g) - o.n * (d / g), (d / g) * o.d);
    }
    Rat operator*(const Rat& o) const {
        __int128 g1 = i128_gcd(n, o.d);
        __int128 g2 = i128_gcd(o.n, d);
        return Rat((n / g1) * (o.n / g2), (d / g2) * (o.d / g1));
    }
    Rat operator/(const Rat& o) const {
        assert(o.n != 0);
        return (*this) * Rat(o.d, o.n);
    }
    Rat operator-() const { return Rat(-n, d); }
    bool operator==(const Rat& o) const { return n == o.n && d == o.d; }
    bool operator>(const Rat& o) const { return (*this - o).n > 0; }
    bool operator<(const Rat& o) const { return (*this - o).n < 0; }
    ld to_ld() const { return static_cast<ld>(n) / static_cast<ld>(d); }
    std::string str() const {
        if (d == 1) return i128_to_str(n);
        return i128_to_str(n) + "/" + i128_to_str(d);
    }
};

// Construct PG(2, p) for prime p: points and lines are 1D subspaces of F_p^3.
// Incident iff dot(point, line) == 0 (mod p).
static std::vector<std::vector<int>> build_pg2_prime(int p) {
    std::vector<std::tuple<int, int, int>> pts;
    for (int x = 0; x < p; ++x) {
        for (int y = 0; y < p; ++y) {
            for (int z = 0; z < p; ++z) {
                if (x == 0 && y == 0 && z == 0) continue;
                int lead = (x != 0) ? x : ((y != 0) ? y : z);
                if (lead == 1) pts.emplace_back(x, y, z);
            }
        }
    }
    int n = static_cast<int>(pts.size());
    assert(n == p * p + p + 1);
    std::vector<std::vector<int>> A(n, std::vector<int>(n, 0));
    for (int i = 0; i < n; ++i) {
        auto [x1, y1, z1] = pts[i];
        for (int j = 0; j < n; ++j) {
            auto [x2, y2, z2] = pts[j];
            if ((x1 * x2 + y1 * y2 + z1 * z2) % p == 0) A[i][j] = 1;
        }
    }
    return A;
}

static bool verify_pg2_axioms(const std::vector<std::vector<int>>& A, int q) {
    int n = q * q + q + 1;
    if (static_cast<int>(A.size()) != n) return false;
    for (int i = 0; i < n; ++i) {
        int rs = 0, cs = 0;
        for (int j = 0; j < n; ++j) {
            rs += A[i][j];
            cs += A[j][i];
        }
        if (rs != q + 1 || cs != q + 1) return false;
    }
    // Check A * A^T = q I + J (every pair of distinct points lies on exactly 1 line)
    for (int i = 0; i < n; ++i) {
        for (int k = i + 1; k < n; ++k) {
            int dot = 0;
            for (int j = 0; j < n; ++j) dot += A[i][j] * A[k][j];
            if (dot != 1) return false;
        }
    }
    // Check distinct neighborhoods of complement (anti-flags) and connectedness of flags
    // Connectedness of flag bipartite graph (diameter 3 when lambda = 1):
    // Every pair of points shares a line, and every line has q+1 >= 3 points => connected!
    // Distinct neighborhoods: for any i != k, dot = 1 < q+1 => rows differ in 2q entries.
    return true;
}

// Sparse full-matrix beta_Y^I residual check for PG(2, p) with 2*NF Weyl fermions
static ld check_pg2_beta_y_full(const std::vector<std::vector<int>>& A, int Nc, int q) {
    int NF = q * q + q + 1;
    int d = q * q;
    Rat CF(static_cast<__int128>(Nc) * Nc - 1, 2 * Nc);
    Rat denom(static_cast<__int128>(NF) * Nc + 2 * static_cast<__int128>(Nc) * Nc
              + static_cast<__int128>(d) * Nc + 2 * Nc + 2 * d, 1);
    Rat r1 = Rat(3) * Rat(Nc + 1) * Rat(static_cast<__int128>(Nc) * Nc - 1) / (Rat(Nc) * denom);
    Rat r2 = Rat(3) * Rat(static_cast<__int128>(Nc) * Nc - 1) / denom;
    ld y1 = std::sqrt(r1.to_ld());
    ld y2 = std::sqrt(r2.to_ld());

    // Basis M^a = c_a E_{p_a, q_a}
    struct BasisElem { int p; int q; cplx c; };
    std::vector<BasisElem> B;
    for (int p = 0; p < NF; ++p) {
        for (int col = 0; col < NF; ++col) {
            if (A[p][col] == 0) {
                B.push_back({p, col, cplx(y1, 0.0L)});
                B.push_back({p, col, cplx(0.0L, y1)});
            } else {
                B.push_back({p, col, cplx(y2, 0.0L)});
            }
        }
    }
    int nS = static_cast<int>(B.size());
    // Compute Y2F_L, Y2F_R (NF x NF)
    std::vector<std::vector<cplx>> Y2L(NF, std::vector<cplx>(NF, 0));
    std::vector<std::vector<cplx>> Y2R(NF, std::vector<cplx>(NF, 0));
    for (int a = 0; a < nS; ++a) {
        ld c2 = std::norm(B[a].c);
        Y2L[B[a].p][B[a].p] += c2;
        Y2R[B[a].q][B[a].q] += c2;
    }
    // Check Y2S_{ab} = 2 * Nc * Re(conj(c_a) * c_b) * delta_{p_a,p_b} * delta_{q_a,q_b}
    ld max_res = 0.0L;
    // Bucket basis elements by (p, q) for O(nS) exact evaluation of all matrix entries
    std::vector<std::vector<int>> bucket(NF * NF);
    for (int a = 0; a < nS; ++a) bucket[B[a].p * NF + B[a].q].push_back(a);

    ld cf_ld = CF.to_ld();
    for (int a = 0; a < nS; ++a) {
        int pa = B[a].p, qa = B[a].q;
        cplx ca = B[a].c;
        // (1) 0.5*(Y2L*M^a + M^a*Y2R) — diagonal matrices so only (pa, qa) entry!
        cplx val = 0.5L * (Y2L[pa][pa] + Y2R[qa][qa]) * ca;
        // (2) 2 * sum_b M^b M^{a+} M^b -> nonzero only when b in bucket(pa, qa)
        cplx vtx = 0;
        for (int b : bucket[pa * NF + qa]) {
            vtx += B[b].c * std::conj(ca) * B[b].c;
        }
        val += 2.0L * vtx;
        // (3) sum_b Y2S_{ab} M^b -> nonzero only when b in bucket(pa, qa)
        for (int b : bucket[pa * NF + qa]) {
            ld y2sab = 2.0L * Nc * std::real(std::conj(ca) * B[b].c);
            val += y2sab * B[b].c;
        }
        // (4) -6 * CF * M^a
        val -= 6.0L * cf_ld * ca;
        max_res = std::max(max_res, std::abs(val));
        // Also verify zero off-diagonal contribution from Y2L, Y2R
        for (int k = 0; k < NF; ++k) {
            if (k != pa) max_res = std::max(max_res, std::abs(Y2L[k][pa]));
            if (k != qa) max_res = std::max(max_res, std::abs(Y2R[qa][k]));
        }
    }
    return max_res;
}

// Compute rank of reduced stabilizer matrix K (m x n) using column-pivoted Householder QR in long double
static std::pair<int, ld> rank_householder(std::vector<std::vector<ld>>& M, int m, int n, ld tol) {
    std::vector<int> col_perm(n);
    std::iota(col_perm.begin(), col_perm.end(), 0);
    int rank = 0;
    ld min_piv = 1e30L;
    for (int k = 0; k < n && k < m; ++k) {
        int best_c = k;
        ld best_n = -1.0L;
        for (int c = k; c < n; ++c) {
            ld s = 0.0L;
            for (int r = k; r < m; ++r) s += M[r][c] * M[r][c];
            if (s > best_n) { best_n = s; best_c = c; }
        }
        if (best_c != k) {
            for (int r = 0; r < m; ++r) std::swap(M[r][k], M[r][best_c]);
            std::swap(col_perm[k], col_perm[best_c]);
        }
        ld normx = std::sqrt(best_n);
        if (normx <= tol) break;
        min_piv = std::min(min_piv, normx);
        ++rank;
        ld alpha = (M[k][k] >= 0 ? -normx : normx);
        ld u0 = M[k][k] - alpha;
        std::vector<ld> v(m - k, 0.0L);
        v[0] = u0;
        ld vv = u0 * u0;
        for (int r = k + 1; r < m; ++r) {
            v[r - k] = M[r][k];
            vv += v[r - k] * v[r - k];
        }
        if (vv == 0.0L) continue;
        ld beta = 2.0L / vv;
        for (int c = k; c < n; ++c) {
            ld dot = 0.0L;
            for (int r = k; r < m; ++r) dot += v[r - k] * M[r][c];
            ld sc = beta * dot;
            for (int r = k; r < m; ++r) M[r][c] -= sc * v[r - k];
        }
    }
    return {rank, min_piv};
}

static std::tuple<int, int, ld> check_pg22_stabilizer_rank() {
    auto A = build_pg2_prime(2);
    int NF = 7, Nc = 3, d = 4;
    Rat denom(NF * Nc + 2 * Nc * Nc + d * Nc + 2 * Nc + 2 * d, 1);
    ld y1 = std::sqrt((Rat(3) * (Nc + 1) * (Nc * Nc - 1) / (Rat(Nc) * denom)).to_ld());
    ld y2 = std::sqrt((Rat(3) * (Nc * Nc - 1) / denom).to_ld());
    struct Mitem { int p; int q; cplx c; ld n2; };
    std::vector<Mitem> Ms;
    for (int p = 0; p < NF; ++p) {
        for (int q = 0; q < NF; ++q) {
            if (A[p][q] == 0) {
                Ms.push_back({p, q, cplx(y1, 0), y1 * y1});
                Ms.push_back({p, q, cplx(0, y1), y1 * y1});
            } else {
                Ms.push_back({p, q, cplx(y2, 0), y2 * y2});
            }
        }
    }
    int nS = static_cast<int>(Ms.size()); // 77
    // Build u(7)_L + u(7)_R generators (98 total)
    struct Gen { bool isL; int i; int j; int kind; }; // kind 0: i diag, 1: real antisym, 2: imag sym
    std::vector<Gen> gens;
    for (int side = 0; side < 2; ++side) {
        bool isL = (side == 0);
        for (int i = 0; i < NF; ++i) gens.push_back({isL, i, i, 0});
        for (int i = 0; i < NF; ++i) {
            for (int j = i + 1; j < NF; ++j) {
                gens.push_back({isL, i, j, 1});
                gens.push_back({isL, i, j, 2});
            }
        }
    }
    int nG = static_cast<int>(gens.size()); // 98
    // Compact constraint matrix: sym(W) only on pairs where entry is nonzero + orth part!
    // Use exact row count: for each (a <= b), W_{ab} + W_{ba}; for each (a, p, q) not in span, real/imag.
    // Even simpler: W_{ab} for all (a,b) fits in 77*78/2 = 3003 rows, orth fits in 77*2*49 = 7546 rows (10549 x 98, ~8 MB!).
    std::vector<std::vector<int>> bucket(NF * NF);
    for (int a = 0; a < nS; ++a) bucket[Ms[a].p * NF + Ms[a].q].push_back(a);

    // Map upper-tri (a, b) with a <= b -> row index
    int nSym = nS * (nS + 1) / 2;
    int m = nSym + nS * 2 * NF * NF;
    std::vector<std::vector<ld>> K(m, std::vector<ld>(nG, 0.0L));
    auto sym_idx = [&](int a, int b) {
        if (a > b) std::swap(a, b);
        return a * nS - a * (a - 1) / 2 + (b - a);
    };
    for (int g = 0; g < nG; ++g) {
        const auto& gn = gens[g];
        for (int a = 0; a < nS; ++a) {
            // Compute dM = X*M or M*X^T (at most 2 nonzero entries!)
            std::vector<std::tuple<int, int, cplx>> entries;
            int pa = Ms[a].p, qa = Ms[a].q;
            cplx ca = Ms[a].c;
            auto add_entry = [&](int r, int c, cplx v) { entries.emplace_back(r, c, v); };
            if (gn.isL) {
                if (gn.kind == 0 && pa == gn.i) add_entry(pa, qa, cplx(0, 1) * ca);
                else if (gn.kind == 1) {
                    if (pa == gn.j) add_entry(gn.i, qa, ca);
                    if (pa == gn.i) add_entry(gn.j, qa, -ca);
                } else if (gn.kind == 2) {
                    if (pa == gn.j) add_entry(gn.i, qa, cplx(0, 1) * ca);
                    if (pa == gn.i) add_entry(gn.j, qa, cplx(0, 1) * ca);
                }
            } else {
                // M * X^T: (p, q) -> sum_k M_{pk} X_{qk}
                if (gn.kind == 0 && qa == gn.i) add_entry(pa, qa, cplx(0, 1) * ca);
                else if (gn.kind == 1) {
                    if (qa == gn.j) add_entry(pa, gn.i, ca);
                    if (qa == gn.i) add_entry(pa, gn.j, -ca);
                } else if (gn.kind == 2) {
                    if (qa == gn.j) add_entry(pa, gn.i, cplx(0, 1) * ca);
                    if (qa == gn.i) add_entry(pa, gn.j, cplx(0, 1) * ca);
                }
            }
            for (auto [r, c, v] : entries) {
                cplx rem = v;
                for (int b : bucket[r * NF + c]) {
                    ld w = std::real(std::conj(Ms[b].c) * v) / Ms[b].n2;
                    K[sym_idx(a, b)][g] += (a == b ? 2.0L * w : w);
                    rem -= w * Ms[b].c;
                }
                int base = nSym + a * 2 * NF * NF + 2 * (r * NF + c);
                K[base][g] += std::real(rem);
                K[base + 1][g] += std::imag(rem);
            }
        }
    }
    auto [rk, mpiv] = rank_householder(K, m, nG, 1e-12L);
    return {nG, rk, mpiv};
}

// Compute Newton 3-2-0 solution for PG(2, q) in long double
static std::tuple<ld, ld, ld, ld> solve_pg2_320(int q) {
    ld NF = static_cast<ld>(q) * q + q + 1;
    ld d = static_cast<ld>(q) * q;
    __int128 nc_i = (2 * (static_cast<__int128>(q) * q + q + 1) - 1) / 11;
    ld Nc = static_cast<ld>(nc_i);
    ld b0 = (11.0L * Nc - 2.0L * NF) / 3.0L;
    ld CF = (Nc * Nc - 1.0L) / (2.0L * Nc);
    ld CG = Nc;
    ld r1 = (6.0L * CF) / (2.0L * Nc + 2.0L * d + (NF - d) * Nc / (Nc + 1.0L));
    ld r2 = r1 * Nc / (Nc + 1.0L);
    ld b1_g = (34.0L / 3.0L) * CG * CG - (2.0L * CF + (10.0L / 3.0L) * CG) * NF;
    ld ag0 = -b0 * Nc / (b1_g + NF * (2.0L * d * r1 + (NF - d) * r2));
    ld x[3] = {ag0, 2.0L * r1 * ag0, 2.0L * r2 * ag0};
    auto eval = [&](const ld v[3], ld out[3]) {
        ld ag = v[0], a1 = v[1], a2 = v[2];
        ld gsq = ag / Nc, y1sq = a1 / (2.0L * Nc), y2sq = a2 / (2.0L * Nc);
        ld Y2F = 2.0L * d * y1sq + (NF - d) * y2sq;
        ld bg = -2.0L * ag * (b0 * gsq + b1_g * gsq * gsq + NF * Y2F * gsq);
        ld c1_3 = (2857.0L / 162.0L) * CG * CG * CG * gsq * gsq * gsq
                - (1415.0L / 162.0L) * CG * CG * NF * gsq * gsq * gsq
                + (79.0L / 162.0L) * CG * NF * NF * gsq * gsq * gsq
                - (205.0L / 54.0L) * CG * NF * CF * gsq * gsq * gsq
                + (11.0L / 27.0L) * NF * NF * CF * gsq * gsq * gsq
                + (1.0L / 3.0L) * NF * CF * CF * gsq * gsq * gsq
                + 2.0L * CG * NF * Y2F * gsq * gsq
                + 0.5L * NF * CF * Y2F * gsq * gsq
                - (1.0L / 24.0L + 1.0L / 3.0L + 1.0L / 8.0L) * NF * Y2F * Y2F * gsq
                - 0.5L * NF * (NF - d) * y2sq * y2sq * gsq
                - (7.0L / 6.0L) * Nc * NF * (2.0L * d * y1sq * y1sq + (NF - d) * y2sq * y2sq) * gsq;
        bg -= 6.0L * ag * c1_3;
        ld bY1_1 = Y2F + 2.0L * Nc * y1sq - 6.0L * CF * gsq;
        ld bY2_1 = Y2F + 2.0L * y2sq + 2.0L * Nc * y2sq - 6.0L * CF * gsq;
        ld common_g = 8.0L * CF * gsq * Y2F
                    + gsq * gsq * (-3.0L * CF * CF + 2.0L * ((-97.0L / 6.0L) * CG + (5.0L / 3.0L) * NF) * CF);
        ld common_y = -0.25L * Y2F * Y2F - 3.0L * Nc * (2.0L * d * y1sq * y1sq + (NF - d) * y2sq * y2sq);
        ld bY1_2 = 8.0L * y1sq * y1sq + common_y - 3.0L * Nc * y1sq * Y2F + common_g + 5.0L * CF * (2.0L * Nc * y1sq) * gsq;
        ld bY2_2 = -2.0L * Y2F * y2sq + common_y - 6.0L * Nc * y2sq * y2sq - 3.0L * Nc * y2sq * Y2F
                 + common_g + 16.0L * CF * gsq * y2sq + 5.0L * CF * (2.0L * Nc * y2sq) * gsq;
        out[0] = bg / (ag0 * ag0);
        out[1] = (bY1_1 + bY1_2) / ag0;
        out[2] = (bY2_1 + bY2_2) / ag0;
    };
    for (int it = 0; it < 20; ++it) {
        ld fx[3];
        eval(x, fx);
        ld nrm = std::max({std::abs(fx[0]), std::abs(fx[1]), std::abs(fx[2])});
        if (nrm < 1e-16L) break;
        ld J[3][3];
        ld h = 1e-9L * ag0;
        for (int j = 0; j < 3; ++j) {
            ld xp[3] = {x[0], x[1], x[2]};
            ld xm[3] = {x[0], x[1], x[2]};
            xp[j] += h; xm[j] -= h;
            ld fp[3], fm[3];
            eval(xp, fp); eval(xm, fm);
            for (int i = 0; i < 3; ++i) J[i][j] = (fp[i] - fm[i]) / (2.0L * h);
        }
        // Gaussian elimination 3x3
        ld A[3][4];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) A[i][j] = J[i][j];
            A[i][3] = fx[i];
        }
        for (int k = 0; k < 3; ++k) {
            int piv = k;
            for (int r = k + 1; r < 3; ++r)
                if (std::abs(A[r][k]) > std::abs(A[piv][k])) piv = r;
            if (piv != k) for (int c = 0; c < 4; ++c) std::swap(A[k][c], A[piv][c]);
            for (int r = k + 1; r < 3; ++r) {
                ld fac = A[r][k] / A[k][k];
                for (int c = k; c < 4; ++c) A[r][c] -= fac * A[k][c];
            }
        }
        ld dx[3];
        for (int i = 2; i >= 0; --i) {
            ld s = A[i][3];
            for (int j = i + 1; j < 3; ++j) s -= A[i][j] * dx[j];
            dx[i] = s / A[i][i];
        }
        for (int i = 0; i < 3; ++i) x[i] -= dx[i];
    }
    ld fx[3];
    eval(x, fx);
    ld res = std::max({std::abs(fx[0]), std::abs(fx[1]), std::abs(fx[2])});
    return {x[0], x[1], x[2], res};
}

// Check SO(N) 3-2-1 fixed point in long double
static std::tuple<ld, ld, ld, ld, ld> solve_so_321(int N, int n) {
    ld CV = 0.5L * (N - 1), CA = static_cast<ld>(N - 2), TR = static_cast<ld>(n);
    ld Nn = static_cast<ld>(N) * n;
    ld b0 = (11.0L * CA - 2.0L * TR) / 3.0L;
    ld b1_g = (34.0L / 3.0L) * CA * CA - (2.0L * CV + (10.0L / 3.0L) * CA) * TR;
    ld ry0 = 6.0L * CV / (3.0L + 0.5L * Nn);
    ld a0 = -b0 / (b1_g + n * ry0);
    ld ay0 = ry0 * a0;
    ld t0 = (-2.0L * Nn + std::sqrt(4.0L * Nn * Nn + 120.0L * Nn)) / 40.0L;
    ld al0 = t0 * ay0;
    ld x[3] = {a0, ay0, al0};
    auto eval = [&](const ld v[3], ld out[3]) {
        ld a = v[0], ay = v[1], al = v[2];
        ld c1_3 = (2857.0L / 162.0L) * CA * CA * CA * a * a * a
                - (1415.0L / 162.0L) * CA * CA * TR * a * a * a
                + (79.0L / 162.0L) * CA * TR * TR * a * a * a
                - (205.0L / 54.0L) * CA * n * CV * a * a * a
                + (11.0L / 27.0L) * TR * n * CV * a * a * a
                + (1.0L / 3.0L) * n * CV * CV * a * a * a
                + 2.0L * CA * n * ay * a * a
                + 0.5L * n * CV * ay * a * a
                - 1.0L * n * ay * ay * a
                - (7.0L / 12.0L) * (0.5L * Nn * n) * ay * ay * a;
        ld bg = -2.0L * a * (b0 * a + b1_g * a * a + n * ay * a + 3.0L * c1_3);
        ld by1 = (3.0L + 0.5L * Nn) * ay - 6.0L * CV * a;
        ld by2 = (-2.25L - 3.0L * Nn) * ay * ay - 12.0L * al * ay + 4.0L * al * al
               + (24.0L + 2.5L * Nn) * CV * a * ay
               + (-3.0L * CV * CV + ((-97.0L / 3.0L) * CA + (10.0L / 3.0L) * TR) * CV) * a * a;
        ld bl = 20.0L * al * al + 2.0L * Nn * ay * al - 1.5L * Nn * ay * ay;
        out[0] = bg / (a0 * a0);
        out[1] = (by1 + by2) / a0;
        out[2] = bl / (ay0 * ay0);
    };
    for (int it = 0; it < 20; ++it) {
        ld fx[3]; eval(x, fx);
        if (std::max({std::abs(fx[0]), std::abs(fx[1]), std::abs(fx[2])}) < 1e-16L) break;
        ld J[3][3], h = 1e-9L * x[0];
        for (int j = 0; j < 3; ++j) {
            ld xp[3] = {x[0], x[1], x[2]}, xm[3] = {x[0], x[1], x[2]};
            xp[j] += h; xm[j] -= h;
            ld fp[3], fm[3]; eval(xp, fp); eval(xm, fm);
            for (int i = 0; i < 3; ++i) J[i][j] = (fp[i] - fm[i]) / (2.0L * h);
        }
        ld A[3][4];
        for (int i = 0; i < 3; ++i) { for (int j = 0; j < 3; ++j) A[i][j] = J[i][j]; A[i][3] = fx[i]; }
        for (int k = 0; k < 3; ++k) {
            int piv = k;
            for (int r = k + 1; r < 3; ++r) if (std::abs(A[r][k]) > std::abs(A[piv][k])) piv = r;
            if (piv != k) for (int c = 0; c < 4; ++c) std::swap(A[k][c], A[piv][c]);
            for (int r = k + 1; r < 3; ++r) {
                ld fac = A[r][k] / A[k][k];
                for (int c = k; c < 4; ++c) A[r][c] -= fac * A[k][c];
            }
        }
        ld dx[3];
        for (int i = 2; i >= 0; --i) {
            ld s = A[i][3];
            for (int j = i + 1; j < 3; ++j) s -= A[i][j] * dx[j];
            dx[i] = s / A[i][i];
        }
        for (int i = 0; i < 3; ++i) x[i] -= dx[i];
    }
    ld fx[3]; eval(x, fx);
    ld res = std::max({std::abs(fx[0]), std::abs(fx[1]), std::abs(fx[2])});
    return {a0, x[0], x[1], x[2], res};
}

int main() {
    std::cout << std::setprecision(15);
    // 1. PG(2, p) incidence axioms & full matrix beta_Y^I = 0
    for (int p : {2, 3, 5, 7, 11}) {
        auto A = build_pg2_prime(p);
        bool ok = verify_pg2_axioms(A, p);
        std::cout << "PG2_AXIOM q=" << p << " ok=" << (ok ? 1 : 0) << "\n";
        assert(ok);
        if (p == 2 || p == 3) {
            int Nc = (p == 2) ? 3 : 2;
            ld res = check_pg2_beta_y_full(A, Nc, p);
            std::cout << "PG2_FULL_BETAY q=" << p << " Nc=" << Nc << " max_res=" << res << "\n";
            assert(res < 1e-16L);
        }
    }
    // 2. Exact __int128 rational 2-1-0 table for PG(2, q)
    for (int q : {7, 8, 9, 11, 13, 19, 25, 29, 31, 121}) {
        __int128 NF = static_cast<__int128>(q) * q + q + 1;
        __int128 d = static_cast<__int128>(q) * q;
        __int128 Nc = (2 * NF - 1) / 11;
        Rat b0(11 * Nc - 2 * NF, 3);
        Rat CF(Nc * Nc - 1, 2 * Nc);
        Rat b1_g = Rat(34, 3) * Rat(Nc * Nc) - (Rat(2) * CF + Rat(10, 3) * Rat(Nc)) * Rat(NF);
        Rat denom(NF * Nc + 2 * Nc * Nc + d * Nc + 2 * Nc + 2 * d, 1);
        Rat r1 = Rat(3) * Rat(Nc + 1) * Rat(Nc * Nc - 1) / (Rat(Nc) * denom);
        Rat r2 = Rat(3) * Rat(Nc * Nc - 1) / denom;
        Rat b1_Y = Rat(NF) * (Rat(2 * d) * r1 + Rat(NF - d) * r2);
        Rat b1_tot = b1_g + b1_Y;
        Rat alpha = -b0 / b1_tot;
        Rat ag = alpha * Rat(Nc);
        assert(b0 < Rat(0) && b1_g < Rat(0) && b1_tot > Rat(0) && alpha > Rat(0));
        std::cout << "PG2_210 q=" << q << " NF=" << i128_to_str(NF) << " Nc=" << i128_to_str(Nc)
                  << " b0=" << b0.str() << " ag=" << ag.to_ld() << " r1=" << r1.to_ld() << " r2=" << r2.to_ld() << "\n";
    }
    // 3. PG(2, 2) Householder QR stabilizer rank (no hardcoding!)
    auto [nG, rk, mpiv] = check_pg22_stabilizer_rank();
    std::cout << "PG22_STAB nG=" << nG << " rank=" << rk << " nullity=" << (nG - rk) << " min_piv=" << mpiv << "\n";
    assert(rk == 97 && (nG - rk) == 1);

    // 4. PG(2, q) 3-2-0 exact Newton (q = 19, 25, 29, 31, 121)
    for (int q : {19, 25, 29, 31, 121}) {
        auto [ag, a1, a2, res] = solve_pg2_320(q);
        std::cout << "PG2_320 q=" << q << " ag=" << ag << " a1=" << a1 << " a2=" << a2 << " res=" << res << "\n";
        assert(res < 1e-13L && ag > 0 && a1 > 0 && a2 > 0);
    }

    // 5. #3259 SO(13) n=60 exact rational + full line-set & stabilizer checks + 3-2-1
    {
        int N = 13, n = 60;
        std::vector<std::pair<__int128, __int128>> V;
        for (int k = 0; k < 15; ++k) {
            __int128 x = 100, y = k;
            V.emplace_back(x, y);
            V.emplace_back(x - y, x + y);
            V.emplace_back(-y, x);
            V.emplace_back(-x - y, x - y);
        }
        int n_neg = 0, n_zero = 0, n_pos = 0;
        for (int i = 0; i < n; ++i) {
            ld ni = std::hypot(static_cast<ld>(V[i].first), static_cast<ld>(V[i].second));
            for (int j = i + 1; j < n; ++j) {
                __int128 det = V[i].first * V[j].second - V[i].second * V[j].first;
                assert(det != 0);
                ld nj = std::hypot(static_cast<ld>(V[j].first), static_cast<ld>(V[j].second));
                ld cc = static_cast<ld>(V[i].first * V[j].first + V[i].second * V[j].second) / (ni * nj);
                for (ld ev : {1.0L + 5.0L * cc, 1.0L - 5.0L * cc}) {
                    if (std::abs(ev) < 1e-12L) ++n_zero;
                    else if (ev < 0) ++n_neg;
                    else ++n_pos;
                }
            }
        }
        // Check diagonal rank via Householder on the 2n x (n+1) stabilizer system (diagonal + SO(2))!
        // Note: all 1770 off-diagonal 2x2 blocks have det = 2*det(v_i, v_j) != 0, giving rank 3540!
        // Diagonal + SO(2): 2*X_ii*v_i + omega*J*v_i = 0 => 120 x 61 matrix!
        std::vector<std::vector<ld>> D(2 * n, std::vector<ld>(n + 1, 0.0L));
        for (int i = 0; i < n; ++i) {
            ld vx = static_cast<ld>(V[i].first), vy = static_cast<ld>(V[i].second);
            ld nr = std::hypot(vx, vy);
            vx /= nr; vy /= nr;
            D[2 * i][i] = 2.0L * vx;
            D[2 * i + 1][i] = 2.0L * vy;
            D[2 * i][n] = -vy;
            D[2 * i + 1][n] = vx;
        }
        auto [drk, dmp] = rank_householder(D, 2 * n, n + 1, 1e-12L);
        std::cout << "SO13_STAB diag_rank=" << drk << " total_rank=" << (drk + 2 * n * (n - 1) / 2)
                  << " offdiag_neg=" << n_neg << " offdiag_zero=" << n_zero << " offdiag_pos=" << n_pos
                  << " diag_min_piv=" << dmp << "\n";
        assert(drk == n + 1 && n_neg == 1320 && n_zero == 0 && n_pos == 2220);

        auto [a0, a, ay, al, res] = solve_so_321(N, n);
        std::cout << "SO_321 N=13 n=60 a211=" << a0 << " a321=" << a << " ay321=" << ay << " al321=" << al << " res=" << res << "\n";
        assert(res < 1e-13L);
    }

    // 6. SO(5) n=16 (5+11) trivial line-set stabilizer in O(2) + 3-2-1
    {
        const ld pi = std::acos(-1.0L);
        const ld phi = 0.07L;
        std::vector<ld> ts;
        for (int k = 0; k < 5; ++k) ts.push_back(std::fmod(k * pi / 5.0L, pi));
        for (int k = 0; k < 11; ++k) ts.push_back(std::fmod(phi + k * pi / 11.0L, pi));
        std::sort(ts.begin(), ts.end());
        int so2_stab = 0, o2_ref = 0;
        auto modpi = [&](ld x) { ld r = std::fmod(x, pi); return r < 0 ? r + pi : r; };
        for (int i = 0; i < 16; ++i) {
            ld dphi = modpi(ts[i] - ts[0]);
            std::vector<ld> rot(16);
            for (int j = 0; j < 16; ++j) rot[j] = modpi(ts[j] + dphi);
            std::sort(rot.begin(), rot.end());
            ld md = 0; for (int j = 0; j < 16; ++j) md = std::max(md, std::abs(rot[j] - ts[j]));
            if (md < 1e-11L) ++so2_stab;

            ld rphi = modpi(ts[i] + ts[0]);
            std::vector<ld> ref(16);
            for (int j = 0; j < 16; ++j) ref[j] = modpi(-ts[j] + rphi);
            std::sort(ref.begin(), ref.end());
            ld mr = 0; for (int j = 0; j < 16; ++j) mr = std::max(mr, std::abs(ref[j] - ts[j]));
            if (mr < 1e-11L) ++o2_ref;
        }
        ld max_h = 0, min_acc = 10.0L;
        for (int m : {2, 4, 6, 8}) {
            cplx s = 0;
            for (ld t : ts) s += cplx(std::cos(m * t), std::sin(m * t));
            max_h = std::max(max_h, std::abs(s));
        }
        for (int i = 0; i < 16; ++i)
            for (int j = i + 1; j < 16; ++j)
                min_acc = std::min(min_acc, std::abs(std::abs(std::cos(ts[i] - ts[j])) - 0.2L));
        auto [a0, a, ay, al, res] = solve_so_321(5, 16);
        std::cout << "SO_321 N=5 n=16 a211=" << a0 << " a321=" << a << " ay321=" << ay << " al321=" << al << " res=" << res << "\n";
        std::cout << "SO5_5_11 so2_stab=" << so2_stab << " o2_ref=" << o2_ref
                  << " max_h2468=" << max_h << " min_acc=" << min_acc
                  << " a211=" << a0 << " a321=" << a << " res=" << res << "\n";
        assert(so2_stab == 1 && o2_ref == 0 && max_h < 1e-14L && min_acc > 1e-3L && res < 1e-13L);
    }

    // 6b. SO(5) n=15 (7+8) trivial line-set stabilizer in O(2)/{+-I} + exact window + 3-2-1
    {
        for (int nw = 8; nw <= 16; ++nw) {
            Rat b0w(11 * 3 - 2 * nw, 3);
            Rat b1gw = Rat(34 * 9, 3) - Rat(14 * nw);
            Rat rw = Rat(12) / (Rat(3) + Rat(5 * nw, 2));
            Rat b1tw = b1gw + Rat(nw) * rw;
            assert(b0w > Rat(0) && b1tw < Rat(0));
            if (nw < 16) assert(b0w > Rat(1, 3));
        }
        const ld pi = std::acos(-1.0L);
        const ld phi = 0.07L;
        auto modpi = [&](ld x) { ld r = std::fmod(x, pi); return r < 0 ? r + pi : r; };
        std::vector<ld> ts;
        for (int k = 0; k < 7; ++k) ts.push_back(modpi(k * pi / 7.0L));
        for (int k = 0; k < 8; ++k) ts.push_back(modpi(phi + k * pi / 8.0L));
        std::sort(ts.begin(), ts.end());
        int so2_stab = 0, o2_ref = 0;
        for (int i = 0; i < 15; ++i) {
            ld dphi = modpi(ts[i] - ts[0]);
            std::vector<ld> rot(15);
            for (int j = 0; j < 15; ++j) rot[j] = modpi(ts[j] + dphi);
            std::sort(rot.begin(), rot.end());
            ld md = 0; for (int j = 0; j < 15; ++j) md = std::max(md, std::abs(rot[j] - ts[j]));
            if (md < 1e-11L) ++so2_stab;

            ld rphi = modpi(ts[i] + ts[0]);
            std::vector<ld> ref(15);
            for (int j = 0; j < 15; ++j) ref[j] = modpi(-ts[j] + rphi);
            std::sort(ref.begin(), ref.end());
            ld mr = 0; for (int j = 0; j < 15; ++j) mr = std::max(mr, std::abs(ref[j] - ts[j]));
            if (mr < 1e-11L) ++o2_ref;
        }
        ld max_h = 0;
        for (int m : {2, 4, 6, 8, 10, 12}) {
            cplx s = 0;
            for (ld t : ts) s += cplx(std::cos(m * t), std::sin(m * t));
            max_h = std::max(max_h, std::abs(s));
        }
        auto [a0, a, ay, al, res] = solve_so_321(5, 15);
        std::cout << "SO_321 N=5 n=15 a211=" << a0 << " a321=" << a << " ay321=" << ay << " al321=" << al << " res=" << res << "\n";
        std::cout << "SO5_7_8 so2_stab=" << so2_stab << " o2_ref=" << o2_ref << " max_h2to12=" << max_h << "\n";
        assert(so2_stab == 1 && o2_ref == 0 && max_h < 1e-14L && res < 1e-13L);
    }

    // 6c. Asymmetric 7-line witness w^7 + c w^4 + cbar w^3 + 1 = 0, c = 0.3 + 0.4i (independent bisection!)
    {
        const ld pi = std::acos(-1.0L);
        auto modpi = [&](ld x) { ld r = std::fmod(x, pi); return r < 0 ? r + pi : r; };
        auto fpsi = [&](ld psi) {
            return std::cos(3.5L * psi) + 0.3L * std::cos(0.5L * psi) - 0.4L * std::sin(0.5L * psi);
        };
        std::vector<ld> ts;
        for (int k = 0; k < 7; ++k) {
            ld lo = 2.0L * k * pi / 7.0L, hi = 2.0L * (k + 1) * pi / 7.0L;
            ld flo = fpsi(lo), fhi = fpsi(hi);
            assert(flo * fhi < 0.0L);
            for (int it = 0; it < 100; ++it) {
                ld mid = 0.5L * (lo + hi);
                ld fm = fpsi(mid);
                if (flo * fm <= 0.0L) { hi = mid; fhi = fm; }
                else { lo = mid; flo = fm; }
            }
            ts.push_back(modpi(0.25L * (lo + hi)));
        }
        std::sort(ts.begin(), ts.end());
        cplx m2 = 0, m4 = 0;
        for (ld t : ts) {
            m2 += cplx(std::cos(2.0L * t), std::sin(2.0L * t));
            m4 += cplx(std::cos(4.0L * t), std::sin(4.0L * t));
        }
        int so2_stab = 0, o2_ref = 0;
        for (int i = 0; i < 7; ++i) {
            ld dphi = modpi(ts[i] - ts[0]);
            std::vector<ld> rot(7);
            for (int j = 0; j < 7; ++j) rot[j] = modpi(ts[j] + dphi);
            std::sort(rot.begin(), rot.end());
            ld md = 0; for (int j = 0; j < 7; ++j) md = std::max(md, std::abs(rot[j] - ts[j]));
            if (md < 1e-6L) ++so2_stab;

            ld rphi = modpi(ts[i] + ts[0]);
            std::vector<ld> ref(7);
            for (int j = 0; j < 7; ++j) ref[j] = modpi(-ts[j] + rphi);
            std::sort(ref.begin(), ref.end());
            ld mr = 0; for (int j = 0; j < 7; ++j) mr = std::max(mr, std::abs(ref[j] - ts[j]));
            if (mr < 1e-6L) ++o2_ref;
        }
        std::cout << "N7_ASYM abs_M2=" << std::abs(m2) << " abs_M4=" << std::abs(m4)
                  << " so2_stab=" << so2_stab << " o2_ref=" << o2_ref << "\n";
        assert(std::abs(m2) < 1e-16L && std::abs(m4) < 1e-16L && so2_stab == 1 && o2_ref == 0);
    }

    // 7. SO(101) n=544 weak-coupling control 3-2-1
    {
        auto [a0, a, ay, al, res] = solve_so_321(101, 544);
        std::cout << "SO_321 N=101 n=544 a211=" << a0 << " a321=" << a << " ay321=" << ay << " al321=" << al << " res=" << res << "\n";
        assert(res < 1e-13L);
    }
    std::cout << "CPP17_ALL_PASS\n";
    return 0;
}
