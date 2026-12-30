#ifndef EOS_Q5_H_
#define EOS_Q5_H_

// Equation of state in (T, mu_B, mu_Q, mu_S, mu_5), built from a single pressure:
//
//   p = p_base(T, b) + dp(T, mu_B, mu_Q, mu_S) + p_5(T, mu_B, mu_Q, mu_S, mu_5)
//
//   p_base   pressure at mu_Q = mu_S = mu_5 = 0, from the output of the BEST code (Press.dat)
//   b        mu_B + mu_Q/2 + rho(T) (mu_S + mu_Q/2). The electric charge is Q = I_3 + (B + S)/2, so half of the
//            baryon number and of the strangeness couples to mu_Q. rho = chi_BS/chi_B is the strangeness per unit
//            of baryon number. The response n_Q(T, mu_B) at mu_Q = 0 is then (1 + rho)/2 times n_B of p_base
//   dp       what is left of the Taylor expansion of lattice QCD in the three charges, up to fourth order
//            (Noronha-Hostler, Parotto, Ratti, Stafford, arXiv:1902.06723): isospin, strangeness and mixed terms
//   p_5      axial sector: chi_5(T) from lattice QCD (arXiv:2405.09484), times the polynomial of massless
//            quarks (arXiv:1412.0311, Eq. 10)
//
// All densities and susceptibilities are analytic derivatives of p, so the thermodynamics is consistent by
// construction. Temperatures and chemical potentials are in MeV, p in MeV^4.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace q5 {

const double PI = 3.14159265358979323846;
const double HBARC = 197.3269804;             // MeV fm
const int NVAR = 5;                           // T, B, Q, S, 5
enum { iT = 0, iB = 1, iQ = 2, iS = 3, i5 = 4 };

struct Thermo {
    double p;                 // MeV^4
    double g[NVAR];           // dp/dT = s, dp/dmu_X = n_X
    double H[NVAR][NVAR];     // second derivatives
};

// ---------------------------------------------------------------------------------------------
// Cubic spline on a uniform grid, with the slopes at both ends given (C2 in the interior)
// ---------------------------------------------------------------------------------------------
inline std::vector<double> splineSlopes(const std::vector<double>& f, double h, double slope0, double slope1) {
    const int n = int(f.size());
    std::vector<double> m(n), c(n), d(n);
    m[0] = slope0; m[n-1] = slope1;
    if (n < 3) return m;
    // m[i-1] + 4 m[i] + m[i+1] = 3 (f[i+1] - f[i-1])/h
    c[1] = 0.25;
    d[1] = (3.*(f[2] - f[0])/h - m[0])*0.25;
    for (int i = 2; i <= n-2; i++) {
        const double w = 1./(4. - c[i-1]);
        c[i] = w;
        d[i] = (3.*(f[i+1] - f[i-1])/h - d[i-1])*w;
    }
    m[n-2] = d[n-2] - c[n-2]*m[n-1];
    for (int i = n-3; i >= 1; i--) m[i] = d[i] - c[i]*m[i+1];
    return m;
}

// Fourth-order one-sided slopes, used at the ends of a table
inline double slopeForward(double f0, double f1, double f2, double f3, double f4, double h) {
    return (-25.*f0 + 48.*f1 - 36.*f2 + 16.*f3 - 3.*f4)/(12.*h);
}

struct Hermite {              // basis functions and derivatives in u = (x - x_i)/h
    double v[4], d[4], c[4];  // f_i, f_{i+1}, h m_i, h m_{i+1}
    void set(double u, double h) {
        const double u2 = u*u, u3 = u2*u;
        v[0] = 2*u3 - 3*u2 + 1; v[1] = 1 - v[0]; v[2] = h*(u3 - 2*u2 + u); v[3] = h*(u3 - u2);
        d[0] = (6*u2 - 6*u)/h;  d[1] = -d[0];    d[2] = 3*u2 - 4*u + 1;    d[3] = 3*u2 - 2*u;
        c[0] = (12*u - 6)/(h*h); c[1] = -c[0];   c[2] = (6*u - 4)/h;       c[3] = (6*u - 2)/h;
    }
};

struct Spline1D {
    double x0 = 0, h = 1;
    std::vector<double> f, m;
    void build(double x0_, double h_, std::vector<double> values) {
        x0 = x0_; h = h_; f = std::move(values);
        const int n = int(f.size());
        m = splineSlopes(f, h, slopeForward(f[0], f[1], f[2], f[3], f[4], h),
                              -slopeForward(f[n-1], f[n-2], f[n-3], f[n-4], f[n-5], h));
    }
    void eval(double x, double& v, double& d1, double& d2) const {
        const int i = std::min(std::max(int((x - x0)/h), 0), int(f.size()) - 2);
        Hermite b; b.set((x - x0)/h - i, h);
        v  = b.v[0]*f[i] + b.v[1]*f[i+1] + b.v[2]*m[i] + b.v[3]*m[i+1];
        d1 = b.d[0]*f[i] + b.d[1]*f[i+1] + b.d[2]*m[i] + b.d[3]*m[i+1];
        d2 = b.c[0]*f[i] + b.c[1]*f[i+1] + b.c[2]*m[i] + b.c[3]*m[i+1];
    }
};

// p/T^4 of the BEST code on its (T, mu_B) grid, as a tensor-product cubic spline
struct Spline2D {
    double t0 = 30, ht = 1, u0 = 0, hu = 1;
    int nt = 0, nu = 0;
    std::vector<std::array<double,4>> z;        // f, f_T, f_mu, f_Tmu
    const std::array<double,4>& at(int i, int j) const { return z[size_t(i)*nu + j]; }

    void build(const std::vector<double>& f) {
        z.assign(size_t(nt)*nu, {0,0,0,0});
        auto idx = [&](int i, int j) { return size_t(i)*nu + j; };
        for (int j = 0; j < nu; j++) {
            std::vector<double> c(nt);
            for (int i = 0; i < nt; i++) c[i] = f[idx(i,j)];
            const auto m = splineSlopes(c, ht, slopeForward(c[0], c[1], c[2], c[3], c[4], ht),
                                             -slopeForward(c[nt-1], c[nt-2], c[nt-3], c[nt-4], c[nt-5], ht));
            for (int i = 0; i < nt; i++) { z[idx(i,j)][0] = c[i]; z[idx(i,j)][1] = m[i]; }
        }
        for (int i = 0; i < nt; i++) for (int k = 0; k < 2; k++) {
            std::vector<double> c(nu);
            for (int j = 0; j < nu; j++) c[j] = z[idx(i,j)][k];
            // even in mu_B: zero slope at mu_B = 0
            const auto m = splineSlopes(c, hu, 0., -slopeForward(c[nu-1], c[nu-2], c[nu-3], c[nu-4], c[nu-5], hu));
            for (int j = 0; j < nu; j++) z[idx(i,j)][k+2] = m[j];
        }
    }
    void eval(double T, double u, double (&r)[6]) const {   // f, f_T, f_mu, f_TT, f_Tmu, f_mumu
        const int i = std::min(std::max(int((T - t0)/ht), 0), nt - 2),
                  j = std::min(std::max(int((u - u0)/hu), 0), nu - 2);
        Hermite a, b;
        a.set((T - t0)/ht - i, ht);
        b.set((u - u0)/hu - j, hu);
        double v[2][2];     // [f or f_mu][...] accumulated in T for each column of mu
        double vT[2][2], vTT[2][2];
        for (int l = 0; l < 2; l++) for (int k = 0; k < 2; k++) {
            const auto &p = at(i, j+l), &q = at(i+1, j+l);
            v[k][l]   = a.v[0]*p[2*k] + a.v[1]*q[2*k] + a.v[2]*p[2*k+1] + a.v[3]*q[2*k+1];
            vT[k][l]  = a.d[0]*p[2*k] + a.d[1]*q[2*k] + a.d[2]*p[2*k+1] + a.d[3]*q[2*k+1];
            vTT[k][l] = a.c[0]*p[2*k] + a.c[1]*q[2*k] + a.c[2]*p[2*k+1] + a.c[3]*q[2*k+1];
        }
        auto along = [&](const double (&w)[4], const double (&y)[2][2]) {
            return w[0]*y[0][0] + w[1]*y[0][1] + w[2]*y[1][0] + w[3]*y[1][1];
        };
        r[0] = along(b.v, v);  r[1] = along(b.v, vT);  r[2] = along(b.d, v);
        r[3] = along(b.v, vTT); r[4] = along(b.d, vT); r[5] = along(b.c, v);
    }
};

// ---------------------------------------------------------------------------------------------
// Parameters
// ---------------------------------------------------------------------------------------------
struct Param {
    std::map<std::string, std::string> v;
    explicit Param(const std::string& path) {
        std::ifstream f(path);
        if (!f) throw std::runtime_error("cannot open the parameter file " + path);
        std::string line;
        while (std::getline(f, line)) {
            line = line.substr(0, line.find('#'));
            const auto eq = line.find('=');
            if (eq == std::string::npos) continue;
            v[trim(line.substr(0, eq))] = trim(line.substr(eq + 1));
        }
    }
    static std::string trim(const std::string& s) {
        const auto a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
        return a == std::string::npos ? "" : s.substr(a, b - a + 1);
    }
    std::string str(const std::string& k, const std::string& def) const {
        const auto it = v.find(k);
        return it == v.end() ? def : it->second;
    }
    double num(const std::string& k, double def) const {
        const auto it = v.find(k);
        return it == v.end() ? def : std::stod(it->second);
    }
};

// ---------------------------------------------------------------------------------------------
// The equation of state
// ---------------------------------------------------------------------------------------------
class EosQ5 {
public:
    enum Baseline { BEST, BQS, MASSLESS };
    Baseline baseline = BEST;
    bool strangeness_neutral = false;           // false: mu_S = 0, true: n_S = 0

    // Domain where the EoS is used. Outside of it the inversion reduces the densities.
    double T_min = 30., T_max = 800., muB_max = 600., muQ_over_T_max = 1.5, muS_over_T_max = 3., mu5_over_T_max = 1.8;

    double g_massless = 42.25;                  // gluons and quarks in p = g pi^2 T^4/90 (baseline = massless)
    std::string description;

    explicit EosQ5(const Param& par) {
        const std::string b = par.str("baseline", "best");
        baseline = b == "best" ? BEST : b == "bqs" ? BQS : MASSLESS;
        if (b != "best" && b != "bqs" && b != "massless") throw std::runtime_error("baseline must be best, bqs or massless");
        strangeness_neutral = par.num("strangeness_neutral", 0) != 0;
        T_min = par.num("T_min", T_min); T_max = par.num("T_max", T_max);
        muB_max = par.num("muB_max", muB_max);
        muQ_over_T_max = par.num("muQ_over_T_max", muQ_over_T_max);
        muS_over_T_max = par.num("muS_over_T_max", muS_over_T_max);
        mu5_over_T_max = par.num("mu5_over_T_max", mu5_over_T_max);
        g_massless = par.num("g_massless", g_massless);

        description = "baseline " + b;
        if (baseline == BEST) {
            const std::string folder = par.str("best_folder", "./CROSSOVER_T155");
            readBest(folder);
            description += " (" + folder + ")";
        }
        if (baseline != MASSLESS) readBqs(par.str("chi_bqs", "./input/Coefficients_BQS.dat"));

        const std::string c5 = par.str("chi5", "lattice");
        if (c5 == "lattice") {
            chi5_mode = LATTICE;
            chi5_T0 = par.num("chi5_T0", chi5_T0);
            chi5_k = par.num("chi5_k", chi5_k);
        }
        else if (c5 == "ideal") chi5_mode = IDEAL;
        else { chi5_mode = FILE_TABLE; readChi5(c5); }
        if (baseline == MASSLESS) chi5_mode = IDEAL;
        description += std::string(", chi5 ") + (baseline == MASSLESS ? "ideal" : c5)
                     + (strangeness_neutral ? ", nS = 0" : ", muS = 0");
    }

    // chi_5/(3T^2), the ratio to three massless flavors, and its derivatives in T
    void axialRatio(double T, double& R, double& R1, double& R2) const {
        if (chi5_mode == IDEAL) { R = 1.; R1 = R2 = 0.; return; }
        if (chi5_mode == LATTICE) {
            const double u = std::pow(chi5_T0/T, chi5_k), k = chi5_k;
            R = std::exp(-u);
            R1 = R*k*u/T;
            R2 = R*(k*u/T*k*u/T - k*(k + 1.)*u/(T*T));
            return;
        }
        const double x = std::min(std::max(T, chi5_table.x0), chi5_table.x0 + chi5_table.h*(chi5_table.f.size() - 1));
        chi5_table.eval(x, R, R1, R2);
    }

    // Pressure and its first and second derivatives. x = T, mu_B, mu_Q, mu_S, mu_5 (MeV).
    void thermo(const double* x, Thermo& o) const {
        const double T = x[iT], B = x[iB], Q = x[iQ], S = x[iS], A = x[i5];
        o.p = 0.;
        for (int a = 0; a < NVAR; a++) { o.g[a] = 0.; for (int b = 0; b < NVAR; b++) o.H[a][b] = 0.; }

        if (baseline == MASSLESS) addMassless(T, B, Q, S, o);
        else addQcd(T, B, Q, S, o);
        addAxial(T, B, Q, S, A, o);

        for (int a = 0; a < NVAR; a++) for (int b = 0; b < a; b++) o.H[a][b] = o.H[b][a];
    }

    // Argument of p_base (the baryon chemical potential when mu_Q = mu_S = 0)
    double baseMu(const double* x) const {
        if (baseline == MASSLESS) return x[iB];
        const double T = std::min(std::max(x[iT], GRID_T0), GRID_T0 + GRID_H*(GRID_N - 1));
        const int i = std::min(int((T - GRID_T0)/GRID_H), GRID_N - 2);
        const double w = (T - GRID_T0)/GRID_H - i, rho = (1. - w)*coef[size_t(i)*n_coef + RHO] + w*coef[size_t(i+1)*n_coef + RHO];
        return x[iB] + 0.5*x[iQ] + rho*(x[iS] + 0.5*x[iQ]);
    }

    static double energy(const double* x, const Thermo& o) {
        double e = x[iT]*o.g[iT] - o.p;
        for (int a = 1; a < NVAR; a++) e += x[a]*o.g[a];
        return e;
    }

    // Inside the box of validity in T and mu (does not look at the sign of the Hessian)
    bool insideBox(const double* x) const {
        const double T = x[iT], tol = 1. + 1e-9;
        return T >= T_min/tol && T <= T_max*tol && std::fabs(x[iB]) <= muB_max*tol && std::fabs(baseMu(x)) <= muB_max*tol
            && std::fabs(x[iQ]) <= muQ_over_T_max*T*tol && std::fabs(x[iS]) <= muS_over_T_max*T*tol
            && std::fabs(x[i5]) <= mu5_over_T_max*T*tol;
    }

    // d p/d e and d p/d n_X from the Hessian, and the speed of sound at constant s/n_X.
    // on[a] tells which chemical potentials are independent. Returns false for a singular Hessian.
    bool pressureDerivatives(const double* x, const Thermo& o, const bool* on, double& dp_de, double* dp_dn, double& cs2) const {
        int id[NVAR], n = 0;
        for (int a = 0; a < NVAR; a++) if (a == iT || on[a]) id[n++] = a;
        // (de, dn) = J (dT, dmu), dp = g.(dT, dmu)  =>  J^T y = g, y = (dp/de, dp/dn)
        double M[NVAR][NVAR+1];
        for (int c = 0; c < n; c++) {
            double je = 0.;
            je = x[iT]*o.H[iT][id[c]];
            for (int a = 1; a < NVAR; a++) je += x[a]*o.H[a][id[c]];
            M[c][0] = je;
            for (int r = 1; r < n; r++) M[c][r] = o.H[id[r]][id[c]];
            M[c][n] = o.g[id[c]];
        }
        for (int k = 0; k < n; k++) {
            int p = k;
            for (int a = k+1; a < n; a++) if (std::fabs(M[a][k]) > std::fabs(M[p][k])) p = a;
            if (M[p][k] == 0.) return false;
            for (int b = 0; b <= n; b++) std::swap(M[k][b], M[p][b]);
            for (int a = k+1; a < n; a++) {
                const double f = M[a][k]/M[k][k];
                for (int b = k; b <= n; b++) M[a][b] -= f*M[k][b];
            }
        }
        double y[NVAR];
        for (int a = n-1; a >= 0; a--) {
            double s = M[a][n];
            for (int b = a+1; b < n; b++) s -= M[a][b]*y[b];
            y[a] = s/M[a][a];
        }
        for (int a = 0; a < NVAR; a++) dp_dn[a] = 0.;
        dp_de = y[0];
        cs2 = y[0];
        const double w = energy(x, o) + o.p;
        for (int r = 1; r < n; r++) { dp_dn[id[r]] = y[r]; cs2 += y[r]*o.g[id[r]]/w; }
        return std::isfinite(cs2);
    }

    // Solves n_S = 0 for mu_S at fixed T and the other mu, when strangeness_neutral is on
    void fixStrangeness(double* x) const {
        if (!strangeness_neutral) { x[iS] = 0.; return; }
        Thermo o;
        for (int it = 0; it < 50; it++) {
            thermo(x, o);
            const double step = o.g[iS]/o.H[iS][iS];
            x[iS] -= std::min(std::max(step, -50.), 50.);
            if (std::fabs(step) < 1e-10) break;
        }
    }

private:
    enum Chi5Mode { LATTICE, IDEAL, FILE_TABLE } chi5_mode = LATTICE;
    // chi_5/(3T^2) = exp[-(T0/T)^k], fitted to Fig. 8 of arXiv:2405.09484 (see input/chi5_lattice.dat)
    double chi5_T0 = 220.8, chi5_k = 2.24;
    Spline1D chi5_table;

    Spline2D best;

    // Coefficients in T, on a common grid. A term is fac Y(T) T^{4-m-n-k} mu_B^m i^n sigma^k, with i = mu_Q and
    // sigma = mu_S + mu_Q/2, the chemical potentials that couple to I_3 and S.
    struct Term { int m, n, k; double fac; };
    std::vector<Term> terms;
    static constexpr double GRID_T0 = 20., GRID_H = 0.5;
    static const int GRID_N = 1661;
    enum { RHO = 0, CHI0 = 1, CHI2B = 2, CHI4B = 3, FIRST_TERM = 4 };
    int n_coef = 0;
    std::vector<double> coef, slope;            // [i_T][coefficient]

    void readBest(const std::string& folder) {
        std::ifstream f(folder + "/Press.dat");
        if (!f) throw std::runtime_error("cannot open " + folder + "/Press.dat. Run the BEST code first, see q5/README.md");
        double mu, T, p;
        std::vector<double> mus, Ts, values;
        while (f >> mu >> T >> p) { mus.push_back(mu); Ts.push_back(T); values.push_back(p); }
        if (values.size() < 100) throw std::runtime_error(folder + "/Press.dat is empty");
        int nu = 1;
        while (nu < int(Ts.size()) && Ts[nu] == Ts[0]) nu++;
        const int nt = int(values.size())/nu;
        if (size_t(nt)*nu != values.size() || nt < 5 || nu < 5) throw std::runtime_error(folder + "/Press.dat is not a rectangular grid");
        best.t0 = Ts[0]; best.ht = (Ts.back() - Ts[0])/(nt - 1);
        best.u0 = mus[0]; best.hu = (mus.back() - mus[0])/(nu - 1);
        best.nt = nt; best.nu = nu;
        for (size_t k = 0; k < values.size(); k++)
            if (std::fabs(Ts[k] - best.t0 - best.ht*double(k/nu)) > 1e-6 || std::fabs(mus[k] - best.u0 - best.hu*double(k%nu)) > 1e-6)
                throw std::runtime_error(folder + "/Press.dat is not a uniform grid");
        if (best.u0 != 0.) throw std::runtime_error(folder + "/Press.dat must start at mu_B = 0");
        best.build(values);
        T_min = std::max(T_min, best.t0);
        T_max = std::min(T_max, Ts.back());
        muB_max = std::min(muB_max, mus.back());
    }

    // 22 coefficients chi_ijk(T) of the BQS expansion: 21 parameters per line, in the order of the EoS_BQS code
    void readBqs(const std::string& path) {
        static const int order[22][3] = {
            {0,0,0},{2,0,0},{0,2,0},{0,0,2},{1,1,0},{1,0,1},{0,1,1},{4,0,0},{0,4,0},{0,0,4},{3,1,0},
            {3,0,1},{0,3,1},{1,3,0},{1,0,3},{0,1,3},{2,2,0},{2,0,2},{0,2,2},{2,1,1},{1,2,1},{1,1,2}};
        std::ifstream f(path);
        if (!f) throw std::runtime_error("cannot open " + path);
        double c[22][21];
        std::string line;
        int k = 0;
        while (k < 22 && std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream is(line);
            for (double& ci : c[k]) if (!(is >> ci)) throw std::runtime_error(path + ": each line needs 21 numbers");
            k++;
        }
        if (k != 22) throw std::runtime_error(path + ": 22 coefficients expected");

        auto chi = [&](int i, int j, int l, double T) {
            int q = 0;
            while (order[q][0] != i || order[q][1] != j || order[q][2] != l) q++;
            const double* a = c[q];
            if (q == 1) {        // chi_2^B has its own functional form
                const double y = 200./T;
                return a[20] + std::exp(-a[0]*y - a[1]*y*y)*a[2]*(1. + std::tanh(a[3]/y + a[4]));
            }
            const double y = 154./T;
            double num = 0., den = 0.;
            for (int r = 9; r >= 0; r--) { num = num*y + a[r]; den = den*y + a[10+r]; }
            return a[20] + num/den;
        };

        // (mu_B, mu_Q, mu_S) = J (b, i, sigma): b couples to B, i to I_3 and sigma to S. Terms that are odd in i
        // vanish by isospin symmetry, and are not used (in the fits they are below 0.02).
        static const double J[3][3] = {{1., -0.5, 0.}, {0., 1., 0.}, {0., -0.5, 1.}};
        static const double factorial[5] = {1,1,2,6,24};
        auto cumulant = [&](int m, int n, int l, double T) {
            int target[4], N = 0;
            for (int a = 0; a < m; a++) target[N++] = 0;
            for (int a = 0; a < n; a++) target[N++] = 1;
            for (int a = 0; a < l; a++) target[N++] = 2;
            double sum = 0.;
            const int total = N == 4 ? 81 : 9;
            for (int code = 0; code < total; code++) {
                int count[3] = {0,0,0}, r = code;
                double w = 1.;
                for (int a = 0; a < N; a++) { const int q = r%3; r /= 3; w *= J[q][target[a]]; count[q]++; }
                if (w != 0.) sum += w*chi(count[0], count[1], count[2], T);
            }
            return sum;
        };

        terms.clear();
        const int list[10][3] = {{0,2,0},{0,0,2},{0,4,0},{0,2,2},{0,0,4},{2,2,0},{1,2,1},{2,0,2},{1,0,3},{3,0,1}};
        for (const auto& t : list) terms.push_back({t[0], t[1], t[2], 1./(factorial[t[0]]*factorial[t[1]]*factorial[t[2]])});

        n_coef = FIRST_TERM + int(terms.size());
        coef.assign(size_t(GRID_N)*n_coef, 0.);
        slope = coef;
        // The fits of the baryon terms lose their relative accuracy at low T. Below T_low they follow the hadron
        // gas: the terms with mu_B go as chi_2^B, and the strange fraction of the baryons as exp(-200 MeV/T).
        const double T_low = 130., width = 10.;
        const double rho_low = chi(1,0,1,T_low)/chi(2,0,0,T_low);
        std::vector<double> at_low(terms.size());
        auto remainder = [&](const Term& t, double T, double rho) {
            // what p_base(T, b + rho sigma) already has is subtracted
            double y = cumulant(t.m, t.n, t.k, T);
            if (t.n == 0) y -= (t.m + t.k == 2 ? chi(2,0,0,T) : chi(4,0,0,T))*std::pow(rho, t.k);
            return y;
        };
        for (size_t t = 0; t < terms.size(); t++) at_low[t] = remainder(terms[t], T_low, rho_low);
        for (int i = 0; i < GRID_N; i++) {
            const double T = GRID_T0 + GRID_H*i;
            double w = std::min(std::max((T - T_low + width)/(2.*width), 0.), 1.);
            w = w*w*w*(10. + w*(-15. + 6.*w));       // 0 below T_low - width, 1 above T_low + width
            const double x2 = chi(2,0,0,T), rho_h = rho_low*std::exp(-200.*(1./T - 1./T_low)),
                         rho = w > 0. ? w*chi(1,0,1,T)/x2 + (1. - w)*rho_h : rho_h;
            double* v = &coef[size_t(i)*n_coef];
            v[RHO] = rho; v[CHI0] = chi(0,0,0,T); v[CHI2B] = x2;
            v[CHI4B] = w*chi(4,0,0,T) + (1. - w)*chi(4,0,0,T_low)*x2/chi(2,0,0,T_low);
            for (size_t t = 0; t < terms.size(); t++) {
                const double fit = remainder(terms[t], T, rho);
                v[FIRST_TERM + t] = terms[t].m == 0 ? fit : w*fit + (1. - w)*at_low[t]*x2/chi(2,0,0,T_low);
            }
        }
        for (int q = 0; q < n_coef; q++) {
            Spline1D s;
            std::vector<double> v(GRID_N);
            for (int i = 0; i < GRID_N; i++) v[i] = coef[size_t(i)*n_coef + q];
            s.build(GRID_T0, GRID_H, v);
            for (int i = 0; i < GRID_N; i++) slope[size_t(i)*n_coef + q] = s.m[i];
        }
    }

    void readChi5(const std::string& path) {   // two columns: T (MeV), chi_5/(3T^2), uniform in T
        std::ifstream f(path);
        if (!f) throw std::runtime_error("cannot open the chi_5 table " + path);
        std::vector<double> T, R;
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream is(line);
            double a, b;
            if (is >> a >> b) { T.push_back(a); R.push_back(b); }
        }
        if (T.size() < 5) throw std::runtime_error(path + ": at least 5 points are needed");
        const double h = (T.back() - T[0])/(T.size() - 1);
        for (size_t i = 0; i < T.size(); i++)
            if (std::fabs(T[i] - T[0] - h*i) > 1e-6*h) throw std::runtime_error(path + ": T must be uniform");
        chi5_table.build(T[0], h, R);
    }

    // Pressure at mu_Q = mu_S = 0 and its derivatives in T and mu_B: p, p_T, p_u, p_TT, p_Tu, p_uu
    void base(double T, double u, const double (&c)[3][FIRST_TERM], double (&q)[6]) const {
        const double T2 = T*T, T3 = T2*T, T4 = T2*T2;
        if (baseline == BEST) {
            const double sign = u < 0. ? -1. : 1.;
            double r[6];
            best.eval(T, std::fabs(u), r);
            q[0] = T4*r[0];
            q[1] = 4*T3*r[0] + T4*r[1];
            q[2] = sign*T4*r[2];
            q[3] = 12*T2*r[0] + 8*T3*r[1] + T4*r[3];
            q[4] = sign*(4*T3*r[2] + T4*r[4]);
            q[5] = T4*r[5];
            return;
        }
        // chi_0 T^4 + chi_2 T^2 u^2/2 + chi_4 u^4/24
        const double u2 = u*u, u4 = u2*u2, *f = c[0], *f1 = c[1], *f2 = c[2];
        q[0] = f[CHI0]*T4 + f[CHI2B]*T2*u2/2. + f[CHI4B]*u4/24.;
        q[1] = f1[CHI0]*T4 + 4*f[CHI0]*T3 + (f1[CHI2B]*T2 + 2*f[CHI2B]*T)*u2/2. + f1[CHI4B]*u4/24.;
        q[2] = f[CHI2B]*T2*u + f[CHI4B]*u2*u/6.;
        q[3] = f2[CHI0]*T4 + 8*f1[CHI0]*T3 + 12*f[CHI0]*T2 + (f2[CHI2B]*T2 + 4*f1[CHI2B]*T + 2*f[CHI2B])*u2/2. + f2[CHI4B]*u4/24.;
        q[4] = (f1[CHI2B]*T2 + 2*f[CHI2B]*T)*u + f1[CHI4B]*u2*u/6.;
        q[5] = f[CHI2B]*T2 + f[CHI4B]*u2/2.;
    }

    void addQcd(double T, double B, double Q, double S, Thermo& o) const {
        // coefficients at T, with first and second derivatives
        const int i = std::min(std::max(int((T - GRID_T0)/GRID_H), 0), GRID_N - 2);
        Hermite h; h.set((T - GRID_T0)/GRID_H - i, GRID_H);
        const double *f0 = &coef[size_t(i)*n_coef], *f1 = f0 + n_coef, *m0 = &slope[size_t(i)*n_coef], *m1 = m0 + n_coef;
        auto value = [&](const double (&w)[4], int q) { return w[0]*f0[q] + w[1]*f1[q] + w[2]*m0[q] + w[3]*m1[q]; };

        double c[3][FIRST_TERM];
        for (int q = 0; q < FIRST_TERM; q++) { c[0][q] = value(h.v, q); c[1][q] = value(h.d, q); c[2][q] = value(h.c, q); }
        const double sigma = S + 0.5*Q, rho = c[0][RHO], rho1 = c[1][RHO], rho2 = c[2][RHO];

        // p_base(T, u), u = b + rho(T) sigma, b = mu_B + mu_Q/2
        double q[6];
        base(T, B + 0.5*Q + rho*sigma, c, q);
        const double uT = rho1*sigma, uTT = rho2*sigma;

        // variables of the sum: T, b, i, sigma
        double p = q[0], g[4] = {q[1] + q[2]*uT, q[2], 0., q[2]*rho}, H[4][4] = {};
        H[0][0] = q[3] + 2.*q[4]*uT + q[5]*uT*uT + q[2]*uTT;
        H[0][1] = q[4] + q[5]*uT;
        H[0][3] = H[0][1]*rho + q[2]*rho1;
        H[1][1] = q[5]; H[1][3] = q[5]*rho; H[3][3] = q[5]*rho*rho;

        const double x[3] = {B + 0.5*Q, Q, sigma};
        double pw[3][5], tp[5];
        for (int a = 0; a < 3; a++) { pw[a][0] = 1.; for (int n = 1; n < 5; n++) pw[a][n] = pw[a][n-1]*x[a]; }
        tp[0] = 1.; for (int n = 1; n < 5; n++) tp[n] = tp[n-1]*T;
        for (size_t k = 0; k < terms.size(); k++) {
            const Term& t = terms[k];
            const int e[3] = {t.m, t.n, t.k}, r = 4 - t.m - t.n - t.k, j = FIRST_TERM + int(k);
            const double y = value(h.v, j), y1 = value(h.d, j), y2 = value(h.c, j);
            const double tn = tp[r], t1 = r > 0 ? r*tp[r-1] : 0., t2 = r > 1 ? r*(r-1)*tp[r-2] : 0.;
            const double a0 = t.fac*y*tn, a1 = t.fac*(y1*tn + y*t1), a2 = t.fac*(y2*tn + 2.*y1*t1 + y*t2);
            double P[3], D[3], E[3];
            for (int a = 0; a < 3; a++) {
                P[a] = pw[a][e[a]];
                D[a] = e[a] > 0 ? e[a]*pw[a][e[a]-1] : 0.;
                E[a] = e[a] > 1 ? e[a]*(e[a]-1)*pw[a][e[a]-2] : 0.;
            }
            const double all = P[0]*P[1]*P[2], G[3] = {D[0]*P[1]*P[2], P[0]*D[1]*P[2], P[0]*P[1]*D[2]};
            p += a0*all; g[0] += a1*all; H[0][0] += a2*all;
            for (int a = 0; a < 3; a++) { g[a+1] += a0*G[a]; H[0][a+1] += a1*G[a]; }
            H[1][1] += a0*E[0]*P[1]*P[2]; H[2][2] += a0*P[0]*E[1]*P[2]; H[3][3] += a0*P[0]*P[1]*E[2];
            H[1][2] += a0*D[0]*D[1]*P[2]; H[1][3] += a0*D[0]*P[1]*D[2]; H[2][3] += a0*P[0]*D[1]*D[2];
        }

        // back to mu_B, mu_Q, mu_S: d/dmu_Q = d/di + (d/db + d/dsigma)/2
        o.p += p;
        o.g[iT] += g[0]; o.g[iB] += g[1]; o.g[iQ] += g[2] + 0.5*(g[1] + g[3]); o.g[iS] += g[3];
        o.H[iT][iT] += H[0][0]; o.H[iT][iB] += H[0][1]; o.H[iT][iQ] += H[0][2] + 0.5*(H[0][1] + H[0][3]); o.H[iT][iS] += H[0][3];
        o.H[iB][iB] += H[1][1];
        o.H[iB][iQ] += H[1][2] + 0.5*(H[1][1] + H[1][3]);
        o.H[iB][iS] += H[1][3];
        o.H[iQ][iQ] += H[2][2] + H[1][2] + H[2][3] + 0.25*(H[1][1] + H[3][3] + 2.*H[1][3]);
        o.H[iQ][iS] += H[2][3] + 0.5*(H[1][3] + H[3][3]);
        o.H[iS][iS] += H[3][3];
    }

    // Quark chemical potentials: mu_f = B_f mu_B + Q_f mu_Q + S_f mu_S
    static const double (&flavorCharge())[3][3] {
        static const double M[3][3] = {{1./3., 2./3., 0.}, {1./3., -1./3., 0.}, {1./3., -1./3., -1.}};
        return M;
    }

    void addMassless(double T, double B, double Q, double S, Thermo& o) const {
        const double T2 = T*T, c = g_massless*PI*PI/90.;
        o.p += c*T2*T2; o.g[iT] += 4*c*T2*T; o.H[iT][iT] += 12*c*T2;
        const auto& M = flavorCharge();
        for (int f = 0; f < 3; f++) {
            const double m = M[f][0]*B + M[f][1]*Q + M[f][2]*S, m2 = m*m;
            const double d1 = 3.*(m*T2/3. + m2*m/(3.*PI*PI)), d2 = 3.*(T2/3. + m2/(PI*PI));
            o.p += 3.*(m2*T2/6. + m2*m2/(12.*PI*PI));
            o.g[iT] += m2*T;
            o.H[iT][iT] += m2;
            for (int a = 0; a < 3; a++) {
                o.g[a+1] += d1*M[f][a];
                o.H[iT][a+1] += 2.*m*T*M[f][a];
                for (int b = a; b < 3; b++) o.H[a+1][b+1] += d2*M[f][a]*M[f][b];
            }
        }
    }

    // p_5 = R(T) [ (Nc Nf/6) T^2 mu5^2 + Nc/(2 pi^2) sum_f mu_f^2 mu5^2 + Nc Nf/(12 pi^2) mu5^4 ]
    void addAxial(double T, double B, double Q, double S, double A, Thermo& o) const {
        double R, R1, R2;
        axialRatio(T, R, R1, R2);
        const auto& M = flavorCharge();
        const double ca = 1.5, cb = 1.5/(PI*PI), cc = 0.75/(PI*PI);
        double sum = 0., d[3] = {0,0,0}, h[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
        for (int f = 0; f < 3; f++) {
            const double m = M[f][0]*B + M[f][1]*Q + M[f][2]*S;
            sum += m*m;
            for (int a = 0; a < 3; a++) { d[a] += 2.*m*M[f][a]; for (int b = 0; b < 3; b++) h[a][b] += 2.*M[f][a]*M[f][b]; }
        }
        const double A2 = A*A;
        const double P = ca*T*T*A2 + cb*sum*A2 + cc*A2*A2,
                     PT = 2.*ca*T*A2, PTT = 2.*ca*A2,
                     PA = 2.*ca*T*T*A + 2.*cb*sum*A + 4.*cc*A2*A,
                     PAA = 2.*ca*T*T + 2.*cb*sum + 12.*cc*A2,
                     PTA = 4.*ca*T*A;
        o.p += R*P;
        o.g[iT] += R1*P + R*PT;
        o.g[i5] += R*PA;
        o.H[iT][iT] += R2*P + 2.*R1*PT + R*PTT;
        o.H[iT][i5] += R1*PA + R*PTA;
        o.H[i5][i5] += R*PAA;
        for (int a = 0; a < 3; a++) {
            o.g[a+1] += R*cb*A2*d[a];
            o.H[iT][a+1] += R1*cb*A2*d[a];
            o.H[a+1][i5] += 2.*R*cb*A*d[a];
            for (int b = a; b < 3; b++) o.H[a+1][b+1] += R*cb*A2*h[a][b];
        }
    }
};

// ---------------------------------------------------------------------------------------------
// Inversion (e, n_B, n_Q, n_5) -> (T, mu_B, mu_Q, mu_5)
//
// The Massieu function p/T is convex in (beta = 1/T, alpha_X = mu_X/T) for a stable EoS, and
// F = p/T + beta e* - sum_X alpha_X n_X* has its only minimum at the solution. Newton's method
// with a line search on F therefore converges from mu = 0.
// ---------------------------------------------------------------------------------------------
class Inversion {
public:
    const EosQ5& eos;
    bool on[NVAR];            // which chemical potentials are unknowns

    Inversion(const EosQ5& e, bool with_Q, bool with_5) : eos(e) {
        on[iT] = true; on[iB] = true; on[iQ] = with_Q; on[iS] = e.strangeness_neutral; on[i5] = with_5;
        const int n = 1601;
        logE.resize(n);
        lnT0 = std::log(eos.T_min); dlnT = (std::log(eos.T_max) - lnT0)/(n - 1);
        for (int i = 0; i < n; i++) {
            const double x[NVAR] = {std::exp(lnT0 + dlnT*i), 0, 0, 0, 0};
            Thermo o; eos.thermo(x, o);
            logE[i] = std::log(EosQ5::energy(x, o));
        }
    }

    double energyMin() const { return std::exp(logE.front()); }
    double energyMax() const { return std::exp(logE.back()); }

    void startAtZeroMu(double e, double* x) const {
        const double le = std::log(e);
        int a = 0, b = int(logE.size()) - 1;
        while (b - a > 1) { const int c = (a + b)/2; (logE[c] <= le ? a : b) = c; }
        double w = (le - logE[a])/(logE[b] - logE[a]);
        w = std::min(std::max(w, 0.), 1.);
        x[iT] = std::exp(lnT0 + dlnT*(a + w));
        for (int k = 1; k < NVAR; k++) x[k] = 0.;
    }

    // Starts from x. target = e, n_B, n_Q, n_S, n_5 (MeV^4, MeV^3). True if the solution is in the domain and stable.
    bool solve(const double* target, double* x) const {
        int id[NVAR], n = 0;
        for (int a = 0; a < NVAR; a++) if (on[a]) id[n++] = a;
        const double scale_n = std::pow(target[iT], 0.75);
        Thermo o;
        eos.thermo(x, o);
        double F = value(target, x, o);
        int pinned = 0;

        for (int it = 0; it < 60; it++) {
            const double T = x[iT], T3 = T*T*T, T4 = T3*T;
            const double e = EosQ5::energy(x, o);
            double r[NVAR], err = std::fabs(e/target[iT] - 1.);
            r[0] = (target[iT] - e)/T4;
            for (int k = 1; k < n; k++) {
                r[k] = (o.g[id[k]] - target[id[k]])/T3;
                err = std::max(err, std::fabs(o.g[id[k]] - target[id[k]])/scale_n);
            }
            double L[NVAR][NVAR];
            hessian(x, o, id, n, L);
            const bool stable = cholesky(n, L);
            if (err < 1e-11) return stable && eos.insideBox(x);
            if (!stable) return false;

            double step[NVAR] = {};
            for (int k = 0; k < n; k++) step[k] = -r[k];
            choleskySolve(n, L, step);

            // d ln(beta) = step[0], d alpha = step[k]
            double l = 1.;
            l = std::min(l, 0.4/std::max(std::fabs(step[0]), 1e-300));
            for (int k = 1; k < n; k++) l = std::min(l, 1.5/std::max(std::fabs(step[k]), 1e-300));

            double slope = 0.;
            for (int k = 0; k < n; k++) slope += r[k]*step[k];
            slope *= T3;

            double y[NVAR];
            bool accepted = false, clipped = false;
            for (int trial = 0; trial < 30; trial++, l *= 0.5) {
                for (int a = 0; a < NVAR; a++) y[a] = x[a];
                const double beta = (1. + l*step[0])/T;
                y[iT] = 1./beta;
                for (int k = 1; k < n; k++) y[id[k]] = (x[id[k]]/T + l*step[k])/beta;
                clipped = clip(y);
                Thermo t;
                eos.thermo(y, t);
                const double Fy = value(target, y, t);
                // near the minimum the changes of F are below its rounding error
                if (std::isfinite(Fy) && Fy <= F + 1e-4*l*slope + 1e-13*std::fabs(F)) {
                    for (int a = 0; a < NVAR; a++) x[a] = y[a];
                    o = t; F = Fy; accepted = true;
                    break;
                }
            }
            if (!accepted) return false;
            pinned = clipped ? pinned + 1 : 0;
            if (pinned > 2) return false;
        }
        return false;
    }

    // Fractions of the densities that fit in the domain at this energy density
    struct Fraction {
        double BQ = 1., A = 1.;                 // of n_B, n_Q and n_S together, and of n_5
        bool all() const { return BQ >= 1. && A >= 1.; }
    };

    // Solves (e, n). Where the domain has no solution, the densities are reduced until there is one: first n_5
    // alone, and n_B and n_Q only if they do not fit with n_5 = 0. The state x is that of the reduced densities,
    // so p, T and mu are continuous at the boundary, and an n_5 that does not fit leaves n_B and n_Q as they are.
    // This matters in the cold fluid: below 100 MeV chi_5 is so small that almost no n_5 fits.
    //
    // For mu_B above 400 to 500 MeV and T < 155 MeV the BEST pressure is not convex, because of the
    // merging with the hadron gas, and there may be a second solution beyond the unstable region. Below 170 MeV
    // a state is accepted only if stable states connect it to mu = 0 at this energy density.
    Fraction solveOrProject(const double* target, double* x) const {
        Fraction f;
        double zero[NVAR], y[NVAR];
        startAtZeroMu(target[iT], zero);
        copy(zero, y);
        if (solve(target, y) && connected(zero, y)) { copy(y, x); return f; }

        double from[NVAR] = {target[iT], 0., 0., 0., 0.}, to[NVAR];
        copy(target, to);
        to[i5] = 0.;
        copy(zero, x);
        f.BQ = reach(zero, from, to, x);
        if (target[i5] != 0.) {
            for (int a = 1; a < NVAR; a++) from[a] = f.BQ*to[a];
            copy(from, to);
            to[i5] = target[i5];
            f.A = reach(zero, from, to, x);
        }
        return f;
    }

private:
    std::vector<double> logE;
    double lnT0, dlnT;

    static void copy(const double* from, double* to) { for (int a = 0; a < NVAR; a++) to[a] = from[a]; }

    // Largest fraction of the way between two sets of densities, at the same e, that has a solution in the domain.
    // x is the state at the start and, at the end, the state at that fraction. zero is the state with mu = 0.
    double reach(const double* zero, const double* from, const double* to, double* x) const {
        double t[NVAR], y[NVAR], good = 0., dl = 1.;
        t[iT] = from[iT];
        while (good < 1.) {
            const double l = std::min(good + dl, 1.);
            for (int a = 1; a < NVAR; a++) t[a] = from[a] + l*(to[a] - from[a]);
            copy(x, y);
            if (solve(t, y) && connected(zero, y)) { good = l; copy(y, x); }
            else { dl *= 0.5; if (dl < 1e-4*std::max(good, 1e-4)) break; }
        }
        return good;
    }

    // True if p/T is convex along the segment from x to y in (1/T, mu/T)
    bool connected(const double* x, const double* y) const {
        if (eos.baseline != EosQ5::BEST || std::min(x[iT], y[iT]) > 170.) return true;
        int id[NVAR], n = 0;
        for (int a = 0; a < NVAR; a++) if (on[a]) id[n++] = a;
        const int m = 8;
        for (int k = 1; k < m; k++) {
            const double w = double(k)/m;
            double z[NVAR], L[NVAR][NVAR];
            z[iT] = 1./((1. - w)/x[iT] + w/y[iT]);
            for (int a = 1; a < NVAR; a++) z[a] = ((1. - w)*x[a]/x[iT] + w*y[a]/y[iT])*z[iT];
            Thermo o;
            eos.thermo(z, o);
            hessian(z, o, id, n, L);
            if (!cholesky(n, L)) return false;
        }
        return true;
    }

    static double value(const double* target, const double* x, const Thermo& o) {
        double F = o.p + target[iT];
        for (int a = 1; a < NVAR; a++) F -= x[a]*target[a];
        return F/x[iT];
    }

    // Keeps the iterations slightly beyond the domain. The solution itself is tested by insideBox.
    bool clip(double* y) const {
        bool c = false;
        auto lim = [&](double& v, double lo, double hi) { if (v < lo) { v = lo; c = true; } if (v > hi) { v = hi; c = true; } };
        lim(y[iT], eos.T_min*0.98, eos.T_max*1.005);
        lim(y[iB], -1.003*eos.muB_max, 1.003*eos.muB_max);
        const double T = y[iT];
        lim(y[iQ], -1.2*eos.muQ_over_T_max*T, 1.2*eos.muQ_over_T_max*T);
        lim(y[iS], -1.2*eos.muS_over_T_max*T, 1.2*eos.muS_over_T_max*T);
        lim(y[i5], -1.2*eos.mu5_over_T_max*T, 1.2*eos.mu5_over_T_max*T);
        return c;
    }

    // Hessian of F/T^3 in (ln beta, alpha)
    static void hessian(const double* x, const Thermo& o, const int* id, int n, double (&h)[NVAR][NVAR]) {
        const double T = x[iT], T2 = T*T, T3 = T2*T;
        double de[NVAR];     // d e/d x_b at fixed mu
        for (int b = 0; b < NVAR; b++) { de[b] = T*o.H[iT][b]; for (int a = 1; a < NVAR; a++) de[b] += x[a]*o.H[a][b]; }
        h[0][0] = de[iT];
        for (int a = 1; a < NVAR; a++) h[0][0] += x[a]/T*de[a];
        h[0][0] /= T3;
        for (int k = 1; k < n; k++) {
            h[0][k] = h[k][0] = -de[id[k]]/T3;
            for (int l = 1; l < n; l++) h[k][l] = o.H[id[k]][id[l]]/T2;
        }
    }

    static bool cholesky(int n, double (&L)[NVAR][NVAR]) {
        for (int j = 0; j < n; j++) {
            double d = L[j][j];
            const double d0 = d;
            for (int k = 0; k < j; k++) d -= L[j][k]*L[j][k];
            if (!(d > 1e-10*std::fabs(d0)) || !std::isfinite(d)) return false;
            L[j][j] = std::sqrt(d);
            for (int i = j+1; i < n; i++) {
                double s = L[i][j];
                for (int k = 0; k < j; k++) s -= L[i][k]*L[j][k];
                L[i][j] = s/L[j][j];
            }
        }
        return true;
    }
    static void choleskySolve(int n, const double (&L)[NVAR][NVAR], double* b) {
        for (int i = 0; i < n; i++) { for (int k = 0; k < i; k++) b[i] -= L[i][k]*b[k]; b[i] /= L[i][i]; }
        for (int i = n-1; i >= 0; i--) { for (int k = i+1; k < n; k++) b[i] -= L[k][i]*b[k]; b[i] /= L[i][i]; }
    }
};

} // namespace q5

#endif // EOS_Q5_H_
