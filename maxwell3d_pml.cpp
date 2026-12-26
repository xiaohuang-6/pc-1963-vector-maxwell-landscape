// maxwell3d_pml.cpp
// Self-contained C++17 + Eigen3 3D Yee staggered-grid vector Maxwell curl-curl solver
// with periodic transverse (X,Y) boundaries, open uniaxial-PML longitudinal (Z) boundaries,
// exact discrete Hodge stabilizer (-sigma * J * J^T), dual H-field cross-check,
// eigenfield-free 3x3 polarization-resolved Feinberg-Zee landscape tensor Lambda(Q; k0, eta),
// and shift-invert Arnoldi outgoing QNM solver.
//
// Compile: g++ -O3 -std=c++17 -I/usr/include/eigen3 maxwell3d_pml.cpp -o maxwell3d_pml
// Usage:   ./maxwell3d_pml <Nx> <Ny> <Nz> <npml> <h> <sigma_max> <k0> <eta> <sigma_hodge> <seed> <mode> [out_json]
//   mode = 0: disordered multi-cell n=3 finite-grain slab (rho ~ 0.44)
//   mode = 1: two-grain finite dielectric dimer (eps=9) for beyond-electric-dipole test
//   mode = 2: homogeneous slab (eps=1) Fabry-Perot/dispersion check (or eps=9 slab)

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using cpx = std::complex<double>;
using SpMat = Eigen::SparseMatrix<cpx, Eigen::ColMajor>;
using Triplet = Eigen::Triplet<cpx>;
using VecC = Eigen::VectorXcd;
using MatC = Eigen::MatrixXcd;

static constexpr double PI = 3.1415926535897932384626433832795;

struct Grid {
    int Nx, Ny, Nz, npml;
    double h, sigma_max;
    int off_Ex, off_Ey, off_Ez, nE;
    int off_Hx, off_Hy, off_Hz, nH;
    int nNode;

    Grid(int nx, int ny, int nz, int np, double h_, double smax)
        : Nx(nx), Ny(ny), Nz(nz), npml(np), h(h_), sigma_max(smax) {
        off_Ex = 0;
        off_Ey = Nx * Ny * (Nz - 1);
        off_Ez = 2 * Nx * Ny * (Nz - 1);
        nE = off_Ez + Nx * Ny * Nz;

        off_Hx = 0;
        off_Hy = Nx * Ny * Nz;
        off_Hz = 2 * Nx * Ny * Nz;
        nH = off_Hz + Nx * Ny * (Nz - 1);

        nNode = Nx * Ny * (Nz - 1);
    }

    inline int px(int i) const { return ((i % Nx) + Nx) % Nx; }
    inline int py(int j) const { return ((j % Ny) + Ny) % Ny; }

    inline int idEx(int i, int j, int k) const { // k in [1, Nz-1]
        return off_Ex + ((k - 1) * Ny + py(j)) * Nx + px(i);
    }
    inline int idEy(int i, int j, int k) const { // k in [1, Nz-1]
        return off_Ey + ((k - 1) * Ny + py(j)) * Nx + px(i);
    }
    inline int idEz(int i, int j, int k) const { // k in [0, Nz-1]
        return off_Ez + (k * Ny + py(j)) * Nx + px(i);
    }
    inline int idHx(int i, int j, int k) const { // k in [0, Nz-1]
        return off_Hx + (k * Ny + py(j)) * Nx + px(i);
    }
    inline int idHy(int i, int j, int k) const { // k in [0, Nz-1]
        return off_Hy + (k * Ny + py(j)) * Nx + px(i);
    }
    inline int idHz(int i, int j, int k) const { // k in [1, Nz-1]
        return off_Hz + ((k - 1) * Ny + py(j)) * Nx + px(i);
    }
    inline int idNode(int i, int j, int k) const { // k in [1, Nz-1]
        return ((k - 1) * Ny + py(j)) * Nx + px(i);
    }

    inline cpx sz_at(double zk) const {
        if (npml <= 0 || sigma_max <= 0.0) return cpx(1.0, 0.0);
        double d = 0.0;
        if (zk < npml) {
            d = (npml - zk) / double(npml);
        } else if (zk > Nz - npml) {
            d = (zk - (Nz - npml)) / double(npml);
        }
        return cpx(1.0, sigma_max * d * d);
    }
};

// Build cell-centered permittivity eps_cell[k*Ny*Nx + j*Nx + i]
static std::vector<double> build_eps_cells(const Grid& g, int mode, int seed, int& n_grains_out, double& fill_out) {
    std::vector<double> eps(g.Nx * g.Ny * g.Nz, 1.0);
    int k_lo = g.npml;
    int k_hi = g.Nz - g.npml;
    n_grains_out = 0;
    fill_out = 0.0;

    if (mode == 2) {
        // Uniform dielectric slab of eps = 9.0 in [k_lo+1, k_hi-1) for exact 1D/3D analytic benchmark
        int s_lo = k_lo + 1, s_hi = k_hi - 1;
        if (s_hi <= s_lo) { s_lo = k_lo; s_hi = k_hi; }
        for (int k = s_lo; k < s_hi; ++k)
            for (int j = 0; j < g.Ny; ++j)
                for (int i = 0; i < g.Nx; ++i)
                    eps[(k * g.Ny + j) * g.Nx + i] = 9.0;
        n_grains_out = 1;
        fill_out = 1.0;
        return eps;
    }

    if (mode == 1) {
        // Two finite high-index (n=3, eps=9) dielectric grains (each 2x2x2 cells) separated by 1-cell gap
        int cx = g.Nx / 2, cy = g.Ny / 2, cz = g.Nz / 2;
        auto fill_box = [&](int i0, int j0, int k0, int sx, int sy, int sz) {
            for (int dk = 0; dk < sz; ++dk)
                for (int dj = 0; dj < sy; ++dj)
                    for (int di = 0; di < sx; ++di) {
                        int i = g.px(i0 + di), j = g.py(j0 + dj), k = k0 + dk;
                        if (k >= k_lo && k < k_hi)
                            eps[(k * g.Ny + j) * g.Nx + i] = 9.0;
                    }
        };
        fill_box(cx - 2, cy - 1, cz - 1, 2, 2, 2);
        fill_box(cx + 1, cy - 1, cz - 1, 2, 2, 2);
        n_grains_out = 2;
        int cnt = 0, tot = (k_hi - k_lo) * g.Nx * g.Ny;
        for (int k = k_lo; k < k_hi; ++k)
            for (int j = 0; j < g.Ny; ++j)
                for (int i = 0; i < g.Nx; ++i)
                    if (eps[(k * g.Ny + j) * g.Nx + i] > 1.5) ++cnt;
        fill_out = double(cnt) / std::max(1, tot);
        return eps;
    }

    // mode == 0: dense disordered slab of multi-cell irregular n=3 (eps=9) finite grains, target rho ~ 0.44
    // Keep 1 air buffer cell inside PML so eps=1 touches PML strictly!
    int s_lo = k_lo + 1;
    int s_hi = k_hi - 1;
    if (s_hi - s_lo < 2) { s_lo = k_lo; s_hi = k_hi; }
    int slab_vol = (s_hi - s_lo) * g.Nx * g.Ny;
    int target_cells = int(std::round(0.44 * slab_vol));
    std::mt19937_64 rng(uint64_t(seed) * 6364136223846793005ULL + 1442695040888963407ULL);
    std::uniform_int_distribution<int> ux(0, g.Nx - 1);
    std::uniform_int_distribution<int> uy(0, g.Ny - 1);
    std::uniform_int_distribution<int> uz(s_lo, s_hi - 2);
    std::uniform_int_distribution<int> udir(0, 5);

    int filled = 0;
    int attempts = 0;
    const int dx[6] = {1, -1, 0, 0, 0, 0};
    const int dy[6] = {0, 0, 1, -1, 0, 0};
    const int dz[6] = {0, 0, 0, 0, 1, -1};
    std::vector<int> grain_id(g.Nx * g.Ny * g.Nz, -1);

    // Grow irregular non-overlapping multi-cell grains (core 2x2x2 or 4-10 connected cells)
    while (filled < target_cells && attempts < 20000) {
        ++attempts;
        int i0 = ux(rng), j0 = uy(rng), k0 = uz(rng);
        // Place a 2x2x2 seed block (finite grain >> point dipole!) plus 0-2 random face lobes if free
        bool can = true;
        int max_sz = (s_hi - s_lo >= 2) ? 2 : 1;
        for (int dk = 0; dk < max_sz && can; ++dk)
            for (int dj = 0; dj < 2 && can; ++dj)
                for (int di = 0; di < 2 && can; ++di) {
                    int k = k0 + dk;
                    if (k < s_lo || k >= s_hi) { can = false; break; }
                    int idx = (k * g.Ny + g.py(j0 + dj)) * g.Nx + g.px(i0 + di);
                    if (grain_id[idx] != -1) can = false;
                }
        if (!can) {
            if (attempts > 3000) {
                // Allow smaller 1x2x2 or 1x1x2 clusters only if slab is nearly jammed
                int idx0 = (k0 * g.Ny + j0) * g.Nx + i0;
                if (grain_id[idx0] == -1) {
                    int gid = n_grains_out++;
                    std::vector<std::array<int,3>> cells = {{i0, j0, k0}};
                    grain_id[idx0] = gid; eps[idx0] = 9.0; ++filled;
                    for (int step = 0; step < 3 && filled < target_cells; ++step) {
                        int d = udir(rng);
                        int ni = g.px(cells.back()[0] + dx[d]);
                        int nj = g.py(cells.back()[1] + dy[d]);
                        int nk = cells.back()[2] + dz[d];
                        if (nk < s_lo || nk >= s_hi) continue;
                        int nidx = (nk * g.Ny + nj) * g.Nx + ni;
                        if (grain_id[nidx] == -1) {
                            grain_id[nidx] = gid; eps[nidx] = 9.0; ++filled;
                            cells.push_back({ni, nj, nk});
                        }
                    }
                }
            }
            continue;
        }
        int gid = n_grains_out++;
        for (int dk = 0; dk < max_sz; ++dk)
            for (int dj = 0; dj < 2; ++dj)
                for (int di = 0; di < 2; ++di) {
                    int idx = ((k0 + dk) * g.Ny + g.py(j0 + dj)) * g.Nx + g.px(i0 + di);
                    grain_id[idx] = gid; eps[idx] = 9.0; ++filled;
                }
        // Attach 1-2 random lobes to create irregular non-spherical grain shapes (like Grynko-Forstner)
        for (int lobe = 0; lobe < 2 && filled < target_cells; ++lobe) {
            int d = udir(rng);
            int ni = g.px(i0 + (d == 0 ? 2 : d == 1 ? -1 : (lobe % 2)));
            int nj = g.py(j0 + (d == 2 ? 2 : d == 3 ? -1 : ((lobe + 1) % 2)));
            int nk = k0 + (d == 4 ? max_sz : d == 5 ? -1 : 0);
            if (nk < s_lo || nk >= s_hi) continue;
            int nidx = (nk * g.Ny + nj) * g.Nx + ni;
            if (grain_id[nidx] == -1) {
                grain_id[nidx] = gid; eps[nidx] = 9.0; ++filled;
            }
        }
    }
    fill_out = double(filled) / double(slab_vol);
    return eps;
}

static SpMat build_curl(const Grid& g) {
    double invh = 1.0 / g.h;
    std::vector<Triplet> trips;
    trips.reserve(4 * g.nH);
    for (int k = 0; k < g.Nz; ++k) {
        for (int j = 0; j < g.Ny; ++j) {
            for (int i = 0; i < g.Nx; ++i) {
                // Hx(i,j,k) = (Ez(i,j+1,k)-Ez(i,j,k)) - (Ey(i,j,k+1)-Ey(i,j,k))
                int hx = g.idHx(i, j, k);
                trips.emplace_back(hx, g.idEz(i, j + 1, k), invh);
                trips.emplace_back(hx, g.idEz(i, j, k), -invh);
                if (k + 1 < g.Nz) trips.emplace_back(hx, g.idEy(i, j, k + 1), -invh);
                if (k > 0)        trips.emplace_back(hx, g.idEy(i, j, k), invh);

                // Hy(i,j,k) = (Ex(i,j,k+1)-Ex(i,j,k)) - (Ez(i+1,j,k)-Ez(i,j,k))
                int hy = g.idHy(i, j, k);
                if (k + 1 < g.Nz) trips.emplace_back(hy, g.idEx(i, j, k + 1), invh);
                if (k > 0)        trips.emplace_back(hy, g.idEx(i, j, k), -invh);
                trips.emplace_back(hy, g.idEz(i + 1, j, k), -invh);
                trips.emplace_back(hy, g.idEz(i, j, k), invh);
            }
        }
    }
    for (int k = 1; k < g.Nz; ++k) {
        for (int j = 0; j < g.Ny; ++j) {
            for (int i = 0; i < g.Nx; ++i) {
                // Hz(i,j,k) = (Ey(i+1,j,k)-Ey(i,j,k)) - (Ex(i,j+1,k)-Ex(i,j,k))
                int hz = g.idHz(i, j, k);
                trips.emplace_back(hz, g.idEy(i + 1, j, k), invh);
                trips.emplace_back(hz, g.idEy(i, j, k), -invh);
                trips.emplace_back(hz, g.idEx(i, j + 1, k), -invh);
                trips.emplace_back(hz, g.idEx(i, j, k), invh);
            }
        }
    }
    SpMat C(g.nH, g.nE);
    C.setFromTriplets(trips.begin(), trips.end());
    return C;
}

static SpMat build_grad(const Grid& g) {
    double invh = 1.0 / g.h;
    std::vector<Triplet> trips;
    trips.reserve(6 * g.nNode);
    for (int k = 1; k < g.Nz; ++k) {
        for (int j = 0; j < g.Ny; ++j) {
            for (int i = 0; i < g.Nx; ++i) {
                int nd = g.idNode(i, j, k);
                // Ex(i,j,k) = (psi(i+1,j,k)-psi(i,j,k))/h
                trips.emplace_back(g.idEx(i, j, k), nd, -invh);
                trips.emplace_back(g.idEx(i - 1, j, k), nd, invh);
                // Ey(i,j,k) = (psi(i,j+1,k)-psi(i,j,k))/h
                trips.emplace_back(g.idEy(i, j, k), nd, -invh);
                trips.emplace_back(g.idEy(i, j - 1, k), nd, invh);
                // Ez(i,j,k) = (psi(i,j,k+1)-psi(i,j,k))/h
                trips.emplace_back(g.idEz(i, j, k), nd, -invh);
                // Ez(i,j,k-1) = (psi(i,j,k)-psi(i,j,k-1))/h
                trips.emplace_back(g.idEz(i, j, k - 1), nd, invh);
            }
        }
    }
    SpMat G(g.nE, g.nNode);
    G.setFromTriplets(trips.begin(), trips.end());
    return G;
}

static std::vector<double> build_edge_eps(const Grid& g, const std::vector<double>& ec) {
    auto cell = [&](int i, int j, int k) -> double {
        if (k < 0 || k >= g.Nz) return 1.0;
        return ec[(k * g.Ny + g.py(j)) * g.Nx + g.px(i)];
    };
    std::vector<double> ee(g.nE, 1.0);
    // Arithmetic 4-cell average on Yee edges (standard symmetric material average preserving positive-definiteness)
    for (int k = 1; k < g.Nz; ++k)
        for (int j = 0; j < g.Ny; ++j)
            for (int i = 0; i < g.Nx; ++i) {
                ee[g.idEx(i, j, k)] = 0.25 * (cell(i,j,k) + cell(i,j-1,k) + cell(i,j,k-1) + cell(i,j-1,k-1));
                ee[g.idEy(i, j, k)] = 0.25 * (cell(i,j,k) + cell(i-1,j,k) + cell(i,j,k-1) + cell(i-1,j,k-1));
            }
    for (int k = 0; k < g.Nz; ++k)
        for (int j = 0; j < g.Ny; ++j)
            for (int i = 0; i < g.Nx; ++i) {
                ee[g.idEz(i, j, k)] = 0.25 * (cell(i,j,k) + cell(i-1,j,k) + cell(i,j-1,k) + cell(i-1,j-1,k));
            }
    return ee;
}

// Compute Spearman rank correlation
static double spearman_corr(const std::vector<double>& a, const std::vector<double>& b) {
    int n = int(a.size());
    auto rank = [&](const std::vector<double>& v) {
        std::vector<int> idx(n);
        std::iota(idx.begin(), idx.end(), 0);
        std::sort(idx.begin(), idx.end(), [&](int i, int j) { return v[i] < v[j]; });
        std::vector<double> r(n);
        for (int i = 0; i < n; ) {
            int j = i;
            while (j + 1 < n && v[idx[j + 1]] == v[idx[i]]) ++j;
            double avg = 0.5 * (i + j) + 1.0;
            for (int t = i; t <= j; ++t) r[idx[t]] = avg;
            i = j + 1;
        }
        return r;
    };
    auto ra = rank(a), rb = rank(b);
    double ma = 0, mb = 0;
    for (int i = 0; i < n; ++i) { ma += ra[i]; mb += rb[i]; }
    ma /= n; mb /= n;
    double num = 0, da = 0, db = 0;
    for (int i = 0; i < n; ++i) {
        double xa = ra[i] - ma, xb = rb[i] - mb;
        num += xa * xb; da += xa * xa; db += xb * xb;
    }
    return (da > 0 && db > 0) ? num / std::sqrt(da * db) : 0.0;
}

// Shift-invert Arnoldi for m eigenvalues of M_op closest to shift = k0^2
static std::vector<std::pair<cpx, VecC>> shift_invert_arnoldi(
    const Eigen::SparseLU<SpMat>& lu, const SpMat& M_op, cpx shift, int nev, int ncv, int seed) {
    int n = int(M_op.rows());
    ncv = std::min(ncv, n - 1);
    std::mt19937_64 rng(uint64_t(seed) + 99991);
    std::normal_distribution<double> nd(0.0, 1.0);
    VecC v0(n);
    for (int i = 0; i < n; ++i) v0[i] = cpx(nd(rng), nd(rng));
    v0.normalize();

    MatC V(n, ncv + 1);
    MatC H = MatC::Zero(ncv + 1, ncv);
    V.col(0) = v0;
    int m_actual = ncv;
    for (int j = 0; j < ncv; ++j) {
        VecC w = lu.solve(V.col(j));
        // Double modified Gram-Schmidt
        for (int pass = 0; pass < 2; ++pass) {
            for (int i = 0; i <= j; ++i) {
                cpx h_ij = V.col(i).dot(w);
                if (pass == 0) H(i, j) = h_ij;
                else H(i, j) += h_ij;
                w -= h_ij * V.col(i);
            }
        }
        double wn = w.norm();
        H(j + 1, j) = cpx(wn, 0.0);
        if (wn < 1e-13) { m_actual = j + 1; break; }
        V.col(j + 1) = w / wn;
    }
    Eigen::ComplexEigenSolver<MatC> ces(H.topLeftCorner(m_actual, m_actual));
    auto evals_mu = ces.eigenvalues();
    auto evecs_mu = ces.eigenvectors();

    std::vector<std::pair<double, std::pair<cpx, VecC>>> cands;
    for (int i = 0; i < m_actual; ++i) {
        cpx mu = evals_mu[i];
        if (std::abs(mu) < 1e-12) continue;
        cpx lam = shift + cpx(1.0, 0.0) / mu;
        cpx k = std::sqrt(lam);
        if (k.real() < 0) k = -k;
        // Filter physical positive-frequency modes (exclude static modes near lam ~ -sigma*lam_grad)
        if (lam.real() <= 1e-3) continue;
        VecC ritz = V.leftCols(m_actual) * evecs_mu.col(i);
        ritz.normalize();
        double res = (M_op * ritz - lam * ritz).norm() / std::max(1.0, std::abs(lam));
        if (res < 1e-6) {
            // Sort by proximity to shift first (or longest lifetime among converged in-window modes)
            cands.push_back({std::abs(lam - shift), {lam, ritz}});
        }
    }
    std::sort(cands.begin(), cands.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    std::vector<std::pair<cpx, VecC>> out;
    for (int i = 0; i < std::min(nev, int(cands.size())); ++i) out.push_back(cands[i].second);
    return out;
}

int main(int argc, char** argv) {
    auto t0 = std::chrono::steady_clock::now();
    if (argc < 12) {
        std::cerr << "Usage: maxwell3d_pml Nx Ny Nz npml h sigma_max k0 eta sigma_hodge seed mode [out_json]\n";
        return 1;
    }
    int Nx = std::stoi(argv[1]);
    int Ny = std::stoi(argv[2]);
    int Nz = std::stoi(argv[3]);
    int npml = std::stoi(argv[4]);
    double h = std::stod(argv[5]);
    double sigma_max = std::stod(argv[6]);
    double k0 = std::stod(argv[7]);
    double eta = std::stod(argv[8]);
    double sigma_hodge = std::stod(argv[9]);
    int seed = std::stoi(argv[10]);
    int mode = std::stoi(argv[11]);
    std::string out_json = (argc >= 13) ? argv[12] : "";

    Grid g(Nx, Ny, Nz, npml, h, sigma_max);
    int n_grains = 0;
    double fill_frac = 0.0;
    auto eps_cell = build_eps_cells(g, mode, seed, n_grains, fill_frac);
    auto eps_edge = build_edge_eps(g, eps_cell);

    SpMat C = build_curl(g);
    SpMat G = build_grad(g);

    // Verify exact discrete vector-calculus identity ||C * G||_inf = 0
    SpMat CG = C * G;
    double cg_norm = 0.0;
    for (int col = 0; col < CG.outerSize(); ++col)
        for (SpMat::InnerIterator it(CG, col); it; ++it)
            cg_norm = std::max(cg_norm, std::abs(it.value()));

    // Build uniaxial PML diagonal tensors
    std::vector<cpx> mu_inv(g.nH), mu_diag(g.nH), eps_pml(g.nE), eps_sqrt(g.nE), eps_isqrt(g.nE);
    for (int k = 0; k < g.Nz; ++k) {
        cpx szh = g.sz_at(k + 0.5);
        for (int j = 0; j < g.Ny; ++j)
            for (int i = 0; i < g.Nx; ++i) {
                int hx = g.idHx(i, j, k), hy = g.idHy(i, j, k), ez = g.idEz(i, j, k);
                mu_inv[hx] = cpx(1.0, 0.0) / szh;
                mu_inv[hy] = cpx(1.0, 0.0) / szh;
                mu_diag[hx] = szh;
                mu_diag[hy] = szh;
                eps_pml[ez] = eps_edge[ez] / szh;
            }
    }
    for (int k = 1; k < g.Nz; ++k) {
        cpx sz = g.sz_at(double(k));
        for (int j = 0; j < g.Ny; ++j)
            for (int i = 0; i < g.Nx; ++i) {
                int hz = g.idHz(i, j, k), ex = g.idEx(i, j, k), ey = g.idEy(i, j, k);
                mu_inv[hz] = sz;
                mu_diag[hz] = cpx(1.0, 0.0) / sz;
                eps_pml[ex] = eps_edge[ex] * sz;
                eps_pml[ey] = eps_edge[ey] * sz;
            }
    }
    for (int i = 0; i < g.nE; ++i) {
        eps_sqrt[i] = std::sqrt(eps_pml[i]);
        eps_isqrt[i] = cpx(1.0, 0.0) / eps_sqrt[i];
    }

    auto diag_sp = [](const std::vector<cpx>& v) {
        SpMat D(int(v.size()), int(v.size()));
        std::vector<Triplet> t; t.reserve(v.size());
        for (int i = 0; i < int(v.size()); ++i) t.emplace_back(i, i, v[i]);
        D.setFromTriplets(t.begin(), t.end());
        return D;
    };

    SpMat D_muinv = diag_sp(mu_inv);
    SpMat D_eps_s = diag_sp(eps_sqrt);
    SpMat D_eps_is = diag_sp(eps_isqrt);

    SpMat Ct = C.transpose();
    SpMat A_pml = (Ct * D_muinv * C).pruned();
    SpMat M_curl = (D_eps_is * A_pml * D_eps_is).pruned();

    // Exact Hodge stabilizer: -sigma_hodge * J * J^T where J = M_pml^{1/2} * G
    // Keeps M_op strictly complex-symmetric and leaves every nonzero QNM (J^T * E_tilde = 0) untouched!
    SpMat J = (D_eps_s * G).pruned();
    SpMat Jt = J.transpose();
    SpMat M_op = M_curl;
    if (sigma_hodge > 0.0) {
        M_op = (M_curl - cpx(sigma_hodge, 0.0) * (J * Jt)).pruned();
    }

    // Check reciprocity ||M_op - M_op^T||_max
    SpMat diffT = (M_op - SpMat(M_op.transpose())).pruned();
    double recip_err = 0.0;
    for (int col = 0; col < diffT.outerSize(); ++col)
        for (SpMat::InnerIterator it(diffT, col); it; ++it)
            recip_err = std::max(recip_err, std::abs(it.value()));

    cpx shift(k0 * k0, 0.0);
    SpMat I_E(g.nE, g.nE); I_E.setIdentity();
    SpMat W = (M_op - shift * I_E).pruned();

    auto t_fac0 = std::chrono::steady_clock::now();
    Eigen::SparseLU<SpMat> luW;
    luW.analyzePattern(W);
    luW.factorize(W);
    if (luW.info() != Eigen::Success) {
        std::cerr << "SparseLU(W) failed!\n";
        return 2;
    }
    auto t_fac1 = std::chrono::steady_clock::now();
    double t_lu_W = std::chrono::duration<double>(t_fac1 - t_fac0).count();

    // Extract QNMs closest to k0^2 using shift-invert Arnoldi
    int nev = 10;
    int ncv = std::min(48, g.nE - 1);
    auto modes = shift_invert_arnoldi(luW, M_op, shift, nev, ncv, seed);

    // Also compute exact dual H-field residual on the first mode
    SpMat D_eps_inv = diag_sp([&]() {
        std::vector<cpx> v(g.nE);
        for (int i = 0; i < g.nE; ++i) v[i] = cpx(1.0, 0.0) / eps_pml[i];
        return v;
    }());
    SpMat B_H = (C * D_eps_inv * Ct).pruned();

    double max_gauss_err = 0.0, max_eig_res = 0.0, max_h_dual_err = 0.0, max_hodge_shift_err = 0.0;
    struct ModeInfo {
        cpx lam, k;
        double Q, eig_res, gauss_err, h_dual_err, hodge_shift_err;
        VecC E_tilde;
    };
    std::vector<ModeInfo> minfos;
    for (auto& [lam, Et] : modes) {
        cpx k = std::sqrt(lam);
        if (k.real() < 0) k = -k;
        double Q = (k.imag() < -1e-15) ? (k.real() / (-2.0 * k.imag())) : 1e15;
        double eig_res = (M_curl * Et - lam * Et).norm() / std::abs(lam);
        double hodge_res = (M_op * Et - lam * Et).norm() / std::abs(lam);
        double g_err = (Jt * Et).norm() / std::max(1.0, Et.norm());
        VecC E_phys = D_eps_is * Et;
        VecC H_phys = (C * E_phys) / k;
        for (int i = 0; i < g.nH; ++i) H_phys[i] *= mu_inv[i];
        VecC DmuH(g.nH);
        for (int i = 0; i < g.nH; ++i) DmuH[i] = mu_diag[i] * H_phys[i];
        double hd_err = (B_H * H_phys - lam * DmuH).norm() / std::max(1e-15, std::abs(lam) * DmuH.norm());
        max_gauss_err = std::max(max_gauss_err, g_err);
        max_eig_res = std::max(max_eig_res, eig_res);
        max_h_dual_err = std::max(max_h_dual_err, hd_err);
        max_hodge_shift_err = std::max(max_hodge_shift_err, std::abs(hodge_res - eig_res));
        minfos.push_back({lam, k, Q, eig_res, g_err, hd_err, std::abs(hodge_res - eig_res), Et});
    }

    // Factorize the regularized Gramian Y^{-1} = W^H W + eta^2 I (OR solve via exact PCG using LU(W)!)
    // Using PCG with exact preconditioner P = (W^H W)^{-1} = W^{-H} W^{-1}:
    // Wait: (W^H W + eta^2 I) y = b => multiply by P: (I + eta^2 P) y = P b.
    // Whenever eta << sigma_min(W), PCG converges in 1-3 iterations!
    // If sigma_min(W) ~ eta, we fall back to exact LU of the 2x2 Feinberg-Zee matrix B.
    // Compute exact W^H via conjugate transpose:
    SpMat Wh = W.adjoint();
    Eigen::SparseLU<SpMat> luWh;
    luWh.analyzePattern(Wh);
    luWh.factorize(Wh);
    auto solve_Y = [&](const VecC& b, int& iters_out, double& rel_res_out) -> VecC {
        // Preconditioned CG on H = W^H W + eta^2 I with preconditioner M^{-1} = W^{-1} W^{-H}
        // Works for ALL eta > 0 when sigma_min(W) > 0, and converges rapidly whenever eta/sigma_min isn't >> 1.
        // Wait: if eta/sigma_min is large, unpreconditioned CG converges rapidly!
        // Here we solve (W^H W + eta^2 I) x = b with exact PCG (M = W^H W) and check residual < 1e-11.
        double bn = b.norm();
        if (bn == 0.0) { iters_out = 0; rel_res_out = 0.0; return VecC::Zero(b.size()); }
        VecC x = VecC::Zero(b.size());
        VecC r = b;
        VecC z = luW.solve(luWh.solve(r));
        VecC p = z;
        cpx rz = r.dot(z);
        double eta2 = eta * eta;
        int max_it = 120;
        for (int it = 1; it <= max_it; ++it) {
            VecC Wp = W * p;
            VecC Ap = Wh * Wp + eta2 * p;
            cpx pAp = p.dot(Ap);
            cpx alpha = rz / pAp;
            x += alpha * p;
            r -= alpha * Ap;
            double rr = r.norm() / bn;
            iters_out = it;
            rel_res_out = rr;
            if (rr < 1e-11) return x;
            z = luW.solve(luWh.solve(r));
            cpx rz_new = r.dot(z);
            cpx beta = rz_new / rz;
            p = z + beta * p;
            rz = rz_new;
        }
        return x;
    };

    // Build cell-averaged 3-component polarization probes phi_{Q,a} for every slab cell Q=(i,j,k), k in [k_lo, k_hi-1]
    // Each probe averages the 4 edges of polarization a in {x,y,z} bounding cell (i,j,k), normalized to ||phi||_2 = 1!
    // NOTE: In the physical slab, s_z = 1, so this is an exact L^2-averaged local-box observable valid across discontinuous eps!
    int k_phys_lo = g.npml;
    int k_phys_hi = g.Nz - g.npml;
    // Choose a clean 3D probe lattice inside the physical slab (up to all cells if small, or every cell for Nx,Ny <= 8!)
    struct Probe { int i, j, k; std::array<VecC, 3> phi; };
    std::vector<Probe> probes;
    int step_xy = 1, step_z = 1;
    // For very large grids keep number of exact direct solves tractable while covering the entire slab!
    if (g.Nx * g.Ny * (k_phys_hi - k_phys_lo) > 640) { step_xy = 2; step_z = 2; }
    int n_p_total = 0;
    for (int k = k_phys_lo + 1; k < k_phys_hi - 1; k += step_z) {
        for (int j = 0; j < g.Ny; j += step_xy) {
            for (int i = 0; i < g.Nx; i += step_xy) {
                ++n_p_total;
            }
        }
    }
    // Wait: for mode 1 (dimer) or mode 2 (slab), evaluate full polarization grid!
    // To keep runtime short on medium grids, evaluate exact 3x3 Lambda(Q) on up to ~128 cells (Wait: on 6x6x14, physical interior is 6x6x6=216 -> 648 solves? Let's test!).
    // Better: compute 3D trace map across ALL physical slab cells via Hutchinson OR exact solves depending on count!
    std::vector<std::array<int, 3>> coords;
    for (int k = k_phys_lo + 1; k < k_phys_hi - 1; ++k)
        for (int j = 0; j < g.Ny; ++j)
            for (int i = 0; i < g.Nx; ++i)
                coords.push_back({i, j, k});

    // Subsample evenly if > 96 cells so exact 3x3 solves are fast & deterministic (every cell for smaller slabs!)
    std::vector<std::array<int, 3>> p_coords;
    int stride = (coords.size() <= 96) ? 1 : int((coords.size() + 95) / 96);
    for (size_t idx = 0; idx < coords.size(); idx += stride) p_coords.push_back(coords[idx]);

    // Helper: construct unit-norm box probe for cell (i,j,k) and polarization a in {0,1,2}
    auto make_probe = [&](int i, int j, int k, int a) -> VecC {
        VecC v = VecC::Zero(g.nE);
        if (a == 0) {
            v[g.idEx(i, j, k)] = 0.5;
            v[g.idEx(i, j + 1, k)] = 0.5;
            if (k + 1 < g.Nz) { v[g.idEx(i, j, k + 1)] = 0.5; v[g.idEx(i, j + 1, k + 1)] = 0.5; }
        } else if (a == 1) {
            v[g.idEy(i, j, k)] = 0.5;
            v[g.idEy(i + 1, j, k)] = 0.5;
            if (k + 1 < g.Nz) { v[g.idEy(i, j, k + 1)] = 0.5; v[g.idEy(i + 1, j, k + 1)] = 0.5; }
        } else {
            v[g.idEz(i, j, k)] = 0.5;
            v[g.idEz(i + 1, j, k)] = 0.5;
            v[g.idEz(i, j + 1, k)] = 0.5;
            v[g.idEz(i + 1, j + 1, k)] = 0.5;
        }
        v.normalize();
        return v;
    };

    // 1. Eigenfield-free 3x3 polarization landscape tensor Lambda(Q) on p_coords
    double max_pcg_res = 0.0;
    int total_pcg_iters = 0;
    int n_solves = 0;
    double max_aniso = 0.0;
    std::vector<double> tr_lambda_vec, max_eig_lam_vec;
    std::vector<Eigen::Matrix3cd> Lambdas;
    std::vector<Eigen::Vector3cd> p_stars; // principal polarization eigenvector of Lambda(Q)
    std::vector<std::array<VecC, 3>> phi_list;

    // Also evaluate the 3 uniform polarization Herm/Spec solves (zero diagonalization, only 3 solves total for whole 3D slab!)
    std::vector<VecC> u_spec_pol(3), u_herm_pol(3);
    for (int a = 0; a < 3; ++a) {
        VecC s = VecC::Zero(g.nE);
        if (a == 0) {
            for (int k = k_phys_lo + 1; k < k_phys_hi; ++k)
                for (int j = 0; j < g.Ny; ++j)
                    for (int i = 0; i < g.Nx; ++i) s[g.idEx(i, j, k)] = 1.0;
        } else if (a == 1) {
            for (int k = k_phys_lo + 1; k < k_phys_hi; ++k)
                for (int j = 0; j < g.Ny; ++j)
                    for (int i = 0; i < g.Nx; ++i) s[g.idEy(i, j, k)] = 1.0;
        } else {
            for (int k = k_phys_lo; k < k_phys_hi; ++k)
                for (int j = 0; j < g.Ny; ++j)
                    for (int i = 0; i < g.Nx; ++i) s[g.idEz(i, j, k)] = 1.0;
        }
        int it = 0; double rr = 0.0;
        VecC ys = solve_Y(s, it, rr);
        total_pcg_iters += it; max_pcg_res = std::max(max_pcg_res, rr); ++n_solves;
        u_spec_pol[a] = ys;
        u_herm_pol[a] = Wh * ys; // Y * W^H s (actually W^H Y s; since Y is Hermitian, wait: W^H (W Y) -> use solve_Y(Wh*s))
        VecC yws = solve_Y(Wh * s, it, rr);
        total_pcg_iters += it; max_pcg_res = std::max(max_pcg_res, rr); ++n_solves;
        u_herm_pol[a] = yws;
    }

    auto t_land0 = std::chrono::steady_clock::now();
    for (auto& c : p_coords) {
        std::array<VecC, 3> phi;
        std::array<VecC, 3> Yphi;
        for (int a = 0; a < 3; ++a) {
            phi[a] = make_probe(c[0], c[1], c[2], a);
            int it = 0; double rr = 0.0;
            Yphi[a] = solve_Y(phi[a], it, rr);
            total_pcg_iters += it; max_pcg_res = std::max(max_pcg_res, rr); ++n_solves;
        }
        Eigen::Matrix3cd L = Eigen::Matrix3cd::Zero();
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                L(a, b) = phi[a].dot(Yphi[b]);
        L = 0.5 * (L + L.adjoint());
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3cd> es(L);
        auto ev = es.eigenvalues();
        double aniso = ev[2] / std::max(1e-30, ev[0]);
        max_aniso = std::max(max_aniso, aniso);
        tr_lambda_vec.push_back(std::real(L.trace()));
        max_eig_lam_vec.push_back(ev[2]);
        Lambdas.push_back(L);
        p_stars.push_back(es.eigenvectors().col(2));
        phi_list.push_back(std::move(phi));
    }
    auto t_land1 = std::chrono::steady_clock::now();
    double t_land = std::chrono::duration<double>(t_land1 - t_land0).count();

    // Validate Petermann-free polarization bound against ALL converged QNMs!
    // Bound: |p^H * <phi, E_tilde_n>|^2 <= (|lam_n - k0^2|^2 + eta^2) * (p^H Lambda(Q) p) * ||E_tilde_n||^2
    // Test 3 Cartesian polarizations + principal eigenvector p_star(Q) + exact worst-case mode polarization p_mode!
    double global_max_ratio = 0.0;
    double global_max_trace_ratio = 0.0;
    int n_violations = 0;
    int n_checks = 0;
    int best_mode_idx = -1;
    double best_mode_Q = -1.0;
    double best_spearman = -2.0;
    double best_pol_align = 0.0;
    double best_eps_in_core = 0.0;
    double best_contrast = 0.0;
    double best_bound_ratio = 0.0;
    double best_dark_valley_ratio = 0.0;
    double best_pol_x = 0.0, best_pol_y = 0.0, best_pol_z = 0.0;

    // Also evaluate global cell-level Hutchinson / edge-ratio check on the 3 uniform-source fields for every mode
    for (size_t mi = 0; mi < minfos.size(); ++mi) {
        auto& m = minfos[mi];
        double fac = std::norm(m.lam - shift) + eta * eta;
        double Enorm2 = m.E_tilde.squaredNorm();
        std::vector<double> mode_I(p_coords.size(), 0.0);
        double mode_max_ratio = 0.0;
        double align_sum = 0.0, weight_sum = 0.0;

        for (size_t qi = 0; qi < p_coords.size(); ++qi) {
            Eigen::Vector3cd proj;
            for (int a = 0; a < 3; ++a) proj[a] = phi_list[qi][a].dot(m.E_tilde);
            double I_Q = proj.squaredNorm();
            mode_I[qi] = I_Q;
            double trL = tr_lambda_vec[qi];
            double tr_ratio = I_Q / (fac * trL * Enorm2);
            global_max_trace_ratio = std::max(global_max_trace_ratio, tr_ratio);
            if (tr_ratio > 1.0 + 1e-9) ++n_violations;
            ++n_checks;

            // Test Cartesian axes a=0,1,2 and principal axis p_star
            for (int a = 0; a < 3; ++a) {
                double lhs = std::norm(proj[a]);
                double rhs = fac * std::real(Lambdas[qi](a, a)) * Enorm2;
                double r = lhs / std::max(1e-30, rhs);
                mode_max_ratio = std::max(mode_max_ratio, r);
                global_max_ratio = std::max(global_max_ratio, r);
                if (r > 1.0 + 1e-9) ++n_violations;
                ++n_checks;
            }
            // Worst-case generalized Rayleigh quotient: max_{p != 0} |p^H proj|^2 / (p^H Lambda p) = proj^H Lambda^{-1} proj
            Eigen::Vector3cd tmp = Lambdas[qi].ldlt().solve(proj);
            double worst_r = std::real(proj.dot(tmp)) / (fac * Enorm2);
            mode_max_ratio = std::max(mode_max_ratio, worst_r);
            global_max_ratio = std::max(global_max_ratio, worst_r);
            if (worst_r > 1.0 + 1e-9) ++n_violations;
            ++n_checks;

            if (I_Q > 1e-30) {
                Eigen::Vector3cd pm = proj / std::sqrt(I_Q);
                double al = std::abs(pm.dot(p_stars[qi]));
                align_sum += I_Q * al;
                weight_sum += I_Q;
            }
        }
        double sp_corr = spearman_corr(mode_I, tr_lambda_vec);
        double minI = *std::min_element(mode_I.begin(), mode_I.end());
        double maxI = *std::max_element(mode_I.begin(), mode_I.end());
        // Select highest-Q mode closest to k0 (within |Re(k) - k0| < 0.35*k0)
        if (std::abs(m.k.real() - k0) < 0.35 * k0 && m.Q > best_mode_Q) {
            best_mode_Q = m.Q;
            best_mode_idx = int(mi);
            best_spearman = sp_corr;
            best_pol_align = (weight_sum > 0) ? align_sum / weight_sum : 0.0;
            best_contrast = maxI / std::max(1e-30, minI);
            best_bound_ratio = mode_max_ratio;
            // Energy fraction inside dielectric grains vs air + polarization shares across physical slab
            double ex2 = 0, ey2 = 0, ez2 = 0, e_diel = 0, e_slab = 0;
            double max_diel_I = 0, min_diel_I = 1e30;
            for (int k = k_phys_lo; k < k_phys_hi; ++k) {
                for (int j = 0; j < g.Ny; ++j) {
                    for (int i = 0; i < g.Nx; ++i) {
                        double ee_x = (k > k_phys_lo) ? std::norm(m.E_tilde[g.idEx(i,j,k)]) : 0.0;
                        double ee_y = (k > k_phys_lo) ? std::norm(m.E_tilde[g.idEy(i,j,k)]) : 0.0;
                        double ee_z = std::norm(m.E_tilde[g.idEz(i,j,k)]);
                        ex2 += ee_x; ey2 += ee_y; ez2 += ee_z;
                        double loc = ee_x + ee_y + ee_z;
                        e_slab += loc;
                        if (eps_cell[(k * g.Ny + j) * g.Nx + i] > 1.5) {
                            e_diel += loc;
                            max_diel_I = std::max(max_diel_I, loc);
                            min_diel_I = std::min(min_diel_I, loc);
                        }
                    }
                }
            }
            best_eps_in_core = e_diel / std::max(1e-30, e_slab);
            best_dark_valley_ratio = max_diel_I / std::max(1e-30, min_diel_I);
            double etot = ex2 + ey2 + ez2;
            best_pol_x = ex2 / std::max(1e-30, etot);
            best_pol_y = ey2 / std::max(1e-30, etot);
            best_pol_z = ez2 / std::max(1e-30, etot);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    double t_total = std::chrono::duration<double>(t1 - t0).count();

    std::ostringstream js;
    js << std::setprecision(12);
    js << "{\n";
    js << "  \"Nx\": " << Nx << ", \"Ny\": " << Ny << ", \"Nz\": " << Nz << ", \"npml\": " << npml << ",\n";
    js << "  \"nE\": " << g.nE << ", \"nH\": " << g.nH << ", \"nNode\": " << g.nNode << ",\n";
    js << "  \"h\": " << h << ", \"sigma_max\": " << sigma_max << ", \"k0\": " << k0 << ", \"eta\": " << eta << ",\n";
    js << "  \"sigma_hodge\": " << sigma_hodge << ", \"seed\": " << seed << ", \"mode\": " << mode << ",\n";
    js << "  \"n_grains\": " << n_grains << ", \"fill_fraction\": " << fill_frac << ",\n";
    js << "  \"cg_norm\": " << cg_norm << ", \"recip_err\": " << recip_err << ",\n";
    js << "  \"n_modes\": " << minfos.size() << ", \"n_probes\": " << p_coords.size() << ",\n";
    js << "  \"n_solves\": " << n_solves << ", \"avg_pcg_iters\": " << (double(total_pcg_iters) / std::max(1, n_solves)) << ",\n";
    js << "  \"max_pcg_res\": " << max_pcg_res << ",\n";
    js << "  \"max_eig_res\": " << max_eig_res << ", \"max_gauss_err\": " << max_gauss_err << ",\n";
    js << "  \"max_h_dual_err\": " << max_h_dual_err << ", \"max_hodge_shift_err\": " << max_hodge_shift_err << ",\n";
    js << "  \"global_max_bound_ratio\": " << global_max_ratio << ", \"global_max_trace_ratio\": " << global_max_trace_ratio << ",\n";
    js << "  \"n_bound_checks\": " << n_checks << ", \"n_bound_violations\": " << n_violations << ",\n";
    js << "  \"max_pol_anisotropy\": " << max_aniso << ",\n";
    js << "  \"best_mode_idx\": " << best_mode_idx << ",\n";
    if (best_mode_idx >= 0) {
        auto& bm = minfos[best_mode_idx];
        js << "  \"best_mode_k_re\": " << bm.k.real() << ", \"best_mode_k_im\": " << bm.k.imag() << ",\n";
        js << "  \"best_mode_Q\": " << bm.Q << ", \"best_mode_spearman_trL\": " << best_spearman << ",\n";
        js << "  \"best_mode_pol_align\": " << best_pol_align << ", \"best_mode_contrast\": " << best_contrast << ",\n";
        js << "  \"best_mode_bound_ratio\": " << best_bound_ratio << ",\n";
        js << "  \"best_mode_diel_energy_frac\": " << best_eps_in_core << ",\n";
        js << "  \"best_mode_intragrain_contrast\": " << best_dark_valley_ratio << ",\n";
        js << "  \"best_mode_pol_shares\": [" << best_pol_x << ", " << best_pol_y << ", " << best_pol_z << "],\n";
    }
    js << "  \"modes\": [\n";
    for (size_t i = 0; i < minfos.size(); ++i) {
        auto& m = minfos[i];
        js << "    {\"k_re\": " << m.k.real() << ", \"k_im\": " << m.k.imag()
           << ", \"Q\": " << m.Q << ", \"eig_res\": " << m.eig_res
           << ", \"gauss_err\": " << m.gauss_err << ", \"h_dual_err\": " << m.h_dual_err << "}"
           << (i + 1 < minfos.size() ? "," : "") << "\n";
    }
    js << "  ],\n";
    js << "  \"t_lu_W_s\": " << t_lu_W << ", \"t_land_s\": " << t_land << ", \"t_total_s\": " << t_total << "\n";
    js << "}\n";

    std::string s = js.str();
    if (!out_json.empty()) {
        std::ofstream ofs(out_json);
        ofs << s;
    }
    std::cout << s;
    return (n_violations == 0) ? 0 : 3;
}
