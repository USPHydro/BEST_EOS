// EoS_Q5: equation of state with mu_B, mu_Q and mu_5, and its inversion to (e, n_B, n_Q, n_5).
// Usage and physics: q5/README.md

#include "eos_q5.h"
#include "table_q5.h"

#include <chrono>
#include <iostream>
#include <memory>
#include <omp.h>

using namespace q5;

namespace {

const double HC3 = HBARC*HBARC*HBARC, GEV_FM3 = HC3*1000.;   // MeV^4 -> GeV/fm^3 is 1/GEV_FM3

int usage(const char* name) {
    std::cerr <<
        "Usage: " << name << " <parameter file> <command>\n\n"
        "  table   <file>                  table in (e, n_B, n_Q, n_5) for PRAIA (eos = 3)\n"
        "  table2d <folder>                EOS_1.dat ... EOS_7.dat in (e, n_B), with mu_Q = mu_5 = 0 (PRAIA, eos = 2)\n"
        "  eval    <points> <out> [table]  EoS at the points T mu_B mu_Q mu_5 (MeV, one per line), and its inversion\n"
        "  check   [table]                 consistency tests\n";
    return 1;
}

double seconds(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// ------------------------------------------------------------------------------------------
int writeTable(const EosQ5& eos, const Param& par, const std::string& path) {
    TableQ5 t;
    t.n[0] = int(par.num("table_ne", 200)); t.n[1] = int(par.num("table_nB", 25));
    t.n[2] = int(par.num("table_nQ", 25));  t.n[3] = int(par.num("table_n5", 17));
    const double e_min = par.num("table_e_min", 1e-3), e_max = par.num("table_e_max", 640.);   // GeV/fm^3
    t.lo[0] = std::log(e_min); t.hi[0] = std::log(e_max);
    if (t.n[2] > 1 && t.n[2]%2 == 0) t.n[2]++;       // n_Q = 0 is a point of the table
    const bool with_Q = t.n[2] > 1, with_5 = t.n[3] > 1;
    const Inversion inv(eos, with_Q, with_5);
    if (e_min*GEV_FM3 < inv.energyMin() || e_max*GEV_FM3 > inv.energyMax())
        throw std::runtime_error("table_e_min or table_e_max is outside of the range of the EoS: "
            + std::to_string(inv.energyMin()/GEV_FM3) + " to " + std::to_string(inv.energyMax()/GEV_FM3) + " GeV/fm^3");

    std::ostringstream c;
    c << eos.description << "\n"
      << "domain: T = " << eos.T_min << " to " << eos.T_max << " MeV, |mu_B| <= " << eos.muB_max << " MeV, |mu_Q|/T <= "
      << eos.muQ_over_T_max << ", |mu_5|/T <= " << eos.mu5_over_T_max << "\n"
      << "axes: ln(e [GeV/fm^3]), t_X = y_X/Y_X with y_X = n_X/e^(3/4), e in fm^-4 and n_X in fm^-3";
    t.comment = c.str();
    t.data.resize(t.nodes()*TableQ5::NQ);

    // Range of each axis: 5% above the largest density of that charge alone
    const int charge[3] = {iB, iQ, i5};
    for (int a = 0; a < 3; a++) {
        t.ymax[a].assign(t.n[0], 1.);
        if (t.n[a+1] < 2) continue;
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < t.n[0]; i++) {
            const double e = std::exp(t.lo[0] + i*t.step(0))*GEV_FM3, e34 = std::pow(e, 0.75);
            double target[NVAR] = {e, 0., 0., 0., 0.}, x[NVAR], y = 1.;
            for (int k = 0; k < 3; k++) {       // the second and third passes refine the precision
                target[charge[a]] = y*e34;
                const Inversion::Fraction f = inv.solveOrProject(target, x);
                y *= std::max(charge[a] == i5 ? f.A : f.BQ, 1e-7)*(k < 2 ? 1.5 : 1.05);
            }
            t.ymax[a][i] = y;
        }
    }

    const auto t0 = std::chrono::steady_clock::now();
    size_t outside = 0;
    #pragma omp parallel for schedule(dynamic, 256) reduction(+:outside)
    for (long k = 0; k < long(t.nodes()); k++) {
        long q = k;
        int id[4];
        for (int a = 3; a >= 0; a--) { id[a] = int(q%t.n[a]); q /= t.n[a]; }
        const double e = std::exp(t.lo[0] + id[0]*t.step(0))*GEV_FM3, e34 = std::pow(e, 0.75), e14 = std::pow(e, 0.25);
        auto y = [&](int a) { return t.n[a] > 1 ? (t.lo[a] + id[a]*t.step(a))*t.ymax[a-1][id[0]] : 0.; };
        const double target[NVAR] = {e, y(1)*e34, y(2)*e34, 0., y(3)*e34};
        double x[NVAR];
        const Inversion::Fraction fit = inv.solveOrProject(target, x);
        Thermo o;
        eos.thermo(x, o);
        double dp_de, dp_dn[NVAR], cs2 = 0.;
        eos.pressureDerivatives(x, o, inv.on, dp_de, dp_dn, cs2);
        float* v = t.node(k);
        v[TableQ5::P] = float(o.p/e);
        v[TableQ5::TEMP] = float(x[iT]/e14);
        v[TableQ5::CS2] = float(std::min(std::max(cs2, 0.), 1.));
        v[TableQ5::MUB] = float(x[iB]/e14);
        v[TableQ5::MUQ] = float(x[iQ]/e14);
        v[TableQ5::MU5] = float(x[i5]/e14);
        v[TableQ5::FIT_BQ] = float(fit.BQ);
        v[TableQ5::FIT_5] = float(fit.A);
        if (!fit.all()) outside++;
    }
    t.write(path);
    std::cout << "Table " << path << ": " << t.n[0] << " x " << t.n[1] << " x " << t.n[2] << " x " << t.n[3] << " = "
              << t.nodes() << " points, " << t.data.size()*sizeof(float)/1e6 << " MB, " << seconds(t0) << " s\n"
              << "Points outside of the domain, filled with the state at its boundary: "
              << 100.*double(outside)/double(t.nodes()) << " %\n";
    return 0;
}

// ------------------------------------------------------------------------------------------
// The seven tables of PRAIA for eos = 2, on the grids of utilities/mapEOS_TmuB_to_enB_test.py
int writeTable2D(const EosQ5& eos, const std::string& folder) {
    const double eb[8] = {0.0, 0.0036, 0.015, 0.045, 0.455, 20.355, 80., 650.};
    const double nb[7] = {0.0025, 0.015, 0.045, 0.25, 3.5, 8.0, 12.};
    const int ne[7] = {61, 60, 61, 122, 200, 400, 400}, nn[7] = {501, 301, 181, 251, 351, 251, 201};
    const Inversion inv(eos, false, false);
    const auto t0 = std::chrono::steady_clock::now();
    for (int it = 0; it < 7; it++) {
        const double de = (eb[it+1] - eb[it])/(ne[it] - 1), dn = nb[it]/(nn[it] - 1);
        std::vector<std::array<double,5>> v(size_t(ne[it])*nn[it]);
        #pragma omp parallel for schedule(dynamic, 64)
        for (long k = 0; k < long(v.size()); k++) {
            const double e = (eb[it] + de*double(k/nn[it]))*GEV_FM3, n = dn*double(k%nn[it])*HC3;
            const double e_use = std::min(std::max(e, inv.energyMin()*(1. + 1e-9)), inv.energyMax()*(1. - 1e-9));
            const double target[NVAR] = {e_use, n, 0., 0., 0.};
            double x[NVAR];
            inv.solveOrProject(target, x);
            Thermo o;
            eos.thermo(x, o);
            double dp_de, dp_dn[NVAR], cs2 = 0.;
            eos.pressureDerivatives(x, o, inv.on, dp_de, dp_dn, cs2);
            const double s = (e + o.p - x[iB]*n)/x[iT];
            v[k] = {x[iT]/1000., x[iB]/1000., std::max(s, 0.)/HC3, o.p/GEV_FM3, std::min(std::max(cs2, 0.), 1.)};
        }
        const std::string path = folder + "/EOS_" + std::to_string(it + 1) + ".dat";
        FILE* f = std::fopen(path.c_str(), "w");
        if (!f) throw std::runtime_error("cannot write " + path);
        std::fprintf(f, "%d %.10g %.10g %d %g %.10g\n", ne[it], eb[it], eb[it] + ne[it]*de, nn[it], 0., nn[it]*dn);
        for (const auto& a : v) std::fprintf(f, "%.10g %.10g %.10g %.10g %.10g 0\n", a[0], a[1], a[2], a[3], a[4]);
        std::fclose(f);
    }
    std::cout << "EOS_1.dat ... EOS_7.dat written to " << folder << " in " << seconds(t0) << " s\n";
    return 0;
}

// ------------------------------------------------------------------------------------------
int evaluate(const EosQ5& eos, const std::string& in, const std::string& out, const std::string& table) {
    std::ifstream f(in);
    if (!f) throw std::runtime_error("cannot open " + in);
    std::unique_ptr<TableQ5> t;
    if (!table.empty()) { t.reset(new TableQ5); t->read(table); }
    const Inversion inv(eos, true, true);

    std::vector<std::array<double,4>> pts;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream is(line);
        std::array<double,4> a;
        if (is >> a[0] >> a[1] >> a[2] >> a[3]) pts.push_back(a);
    }
    std::vector<std::array<double,25>> r(pts.size());
    #pragma omp parallel for schedule(dynamic, 64)
    for (long k = 0; k < long(pts.size()); k++) {
        double x[NVAR] = {pts[k][0], pts[k][1], pts[k][2], 0., pts[k][3]};
        eos.fixStrangeness(x);
        Thermo o;
        eos.thermo(x, o);
        const double T = x[iT], T3 = T*T*T, T4 = T3*T, e = EosQ5::energy(x, o);
        double dp_de, dp_dn[NVAR], cs2 = NAN;
        eos.pressureDerivatives(x, o, inv.on, dp_de, dp_dn, cs2);
        const double target[NVAR] = {e, o.g[iB], o.g[iQ], eos.strangeness_neutral ? 0. : o.g[iS], o.g[i5]};
        double y[NVAR] = {NAN, NAN, NAN, NAN, NAN};
        if (e > inv.energyMin() && e < inv.energyMax()) inv.solveOrProject(target, y);
        auto& v = r[k];
        v = {T, x[iB], x[iQ], x[iS], x[i5], eos.insideBox(x) ? 1. : 0., o.p/T4, e/T4, o.g[iT]/T3, o.g[iB]/T3, o.g[iQ]/T3,
             o.g[iS]/T3, o.g[i5]/T3, cs2, y[iT], y[iB], y[iQ], y[i5], NAN, NAN, NAN, NAN, NAN, NAN, NAN};
        if (t) {
            const double hc4 = HC3*HBARC, d[3] = {o.g[iB]/HC3, o.g[iQ]/HC3, o.g[i5]/HC3};
            TableQ5Point w;
            t->interpolate(e/hc4, d, w);
            v[18] = w.T*HBARC; v[19] = w.mu[0]*HBARC; v[20] = w.mu[1]*HBARC; v[21] = w.mu[2]*HBARC;
            v[22] = w.p*hc4/T4; v[23] = w.cs2; v[24] = std::min(w.fit_BQ, w.fit_5);
        }
    }
    FILE* g = std::fopen(out.c_str(), "w");
    if (!g) throw std::runtime_error("cannot write " + out);
    std::fprintf(g, "# T mu_B mu_Q mu_S mu_5 (MeV) | in_domain p/T^4 e/T^4 s/T^3 n_B/T^3 n_Q/T^3 n_S/T^3 n_5/T^3 cs2 |"
                    " Newton inversion: T mu_B mu_Q mu_5 | table: T mu_B mu_Q mu_5 p/T^4 cs2 fit\n");
    for (const auto& v : r) { for (double a : v) std::fprintf(g, "%.10g ", a); std::fprintf(g, "\n"); }
    std::fclose(g);
    std::cout << pts.size() << " points written to " << out << "\n";
    return 0;
}

// ------------------------------------------------------------------------------------------
struct Random {     // small deterministic generator, so that the tests are reproducible
    unsigned long long s = 88172645463325252ULL;
    double operator()() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return double(s >> 11)/9007199254740992.0; }
};

double percentile(std::vector<double> v, double q) {
    if (v.empty()) return NAN;
    std::sort(v.begin(), v.end());
    return v[std::min(v.size() - 1, size_t(q*double(v.size())))];
}

int check(const EosQ5& eos, const std::string& table) {
    Random rnd;
    bool good = true;
    std::cout << eos.description << "\n\n";

    // 1. derivatives against finite differences
    double worst1 = 0., worst2 = 0.;
    for (int k = 0; k < 2000; k++) {
        const double T = std::max(60., eos.T_min + 5) + (eos.T_max - 10 - std::max(60., eos.T_min + 5))*rnd();
        double x[NVAR] = {T, (2*rnd() - 1)*std::min(0.98*eos.muB_max, 3*T), (2*rnd() - 1)*T, (2*rnd() - 1)*T*(eos.strangeness_neutral ? 1 : 0),
                          (2*rnd() - 1)*T};
        Thermo o, a, b;
        eos.thermo(x, o);
        for (int i = 0; i < NVAR; i++) {
            if (i == iS && !eos.strangeness_neutral) continue;
            double y[NVAR], z[NVAR];
            const double h = 1e-3*T;
            for (int j = 0; j < NVAR; j++) y[j] = z[j] = x[j];
            y[i] += h; z[i] -= h;
            eos.thermo(y, a); eos.thermo(z, b);
            worst1 = std::max(worst1, std::fabs((a.p - b.p)/(2*h) - o.g[i])/(T*T*T));
            for (int j = 0; j < NVAR; j++) {
                if (j == iS && !eos.strangeness_neutral) continue;
                worst2 = std::max(worst2, std::fabs((a.g[j] - b.g[j])/(2*h) - o.H[i][j])/(T*T));
            }
        }
    }
    std::cout << "1. Derivatives against finite differences: largest difference " << worst1 << " (first, /T^3) and "
              << worst2 << " (second, /T^2)\n";
    good = good && worst1 < 1e-3 && worst2 < 0.2;

    // 2. (T, mu) -> (e, n) -> (T, mu), at random points of the domain
    const Inversion inv(eos, true, true);
    int tried = 0, unstable = 0, projected = 0, other = 0;
    double errT = 0., errMu = 0., spent = 0.;
    for (int k = 0; k < 100000; k++) {
        const double T0 = std::max(eos.T_min*1.02, 70.), T = T0 + (eos.T_max*0.995 - T0)*rnd();
        double x[NVAR] = {T, (2*rnd() - 1)*0.999*eos.muB_max, (2*rnd() - 1)*0.999*eos.muQ_over_T_max*T, 0.,
                          (2*rnd() - 1)*0.999*eos.mu5_over_T_max*T};
        eos.fixStrangeness(x);
        Thermo o;
        eos.thermo(x, o);
        const double e = EosQ5::energy(x, o);
        const double target[NVAR] = {e, o.g[iB], o.g[iQ], eos.strangeness_neutral ? 0. : o.g[iS], o.g[i5]};
        double y[NVAR];
        for (int a = 0; a < NVAR; a++) y[a] = x[a];
        if (!(e > inv.energyMin()) || !(e < inv.energyMax()) || !inv.solve(target, y)) { unstable++; continue; }
        const auto t1 = std::chrono::steady_clock::now();
        const bool in = inv.solveOrProject(target, y).all();
        const double dt = seconds(t1);
        if (!in) { projected++; continue; }
        double dmu = 0.;
        for (int a = 1; a < NVAR; a++) dmu = std::max(dmu, std::fabs(y[a] - x[a]));
        if (std::fabs(y[iT] - T) > 0.01 || dmu > 0.1) { other++; continue; }
        tried++;
        spent += dt;
        errT = std::max(errT, std::fabs(y[iT] - T));
        errMu = std::max(errMu, dmu);
    }
    const double all = 0.01*(tried + unstable + projected + other);
    std::cout << "2. Round trip (T, mu) -> (e, n) -> (T, mu) by Newton, started from mu = 0, for T > 70 MeV:\n"
              << "   " << tried << " points recovered, largest error " << errT << " MeV in T and " << errMu << " MeV in mu, "
              << 1e6*spent/std::max(tried, 1) << " us per point\n"
              << "   " << unstable/all << " % of the box is unstable or out of range in e, " << projected/all
              << " % is not connected to mu = 0 by stable states, " << other/all << " % has another solution\n";
    good = good && other < 1e-3*100*all && errT < 1e-2;

    if (table.empty()) { std::cout << (good ? "\nOK\n" : "\nFAILED\n"); return good ? 0 : 1; }

    // 3. table against the direct inversion, for fluid-like states
    TableQ5 t;
    t.read(table);
    std::vector<double> eT, eP, eB, eQ, e5, eC, eD, eS;
    const double hc4 = HC3*HBARC;
    double time_table = 0.;
    const bool withQ = t.n[2] > 1, with5 = t.n[3] > 1;
    const Inversion invt(eos, withQ, with5);
    for (int k = 0; k < 200000; k++) {
        const double T = 110. + 400.*rnd();
        double x[NVAR] = {T, (2*rnd() - 1)*std::min(0.95*eos.muB_max, 3.*T), withQ ? (2*rnd() - 1)*0.5*T : 0., 0.,
                          with5 ? (2*rnd() - 1)*0.95*eos.mu5_over_T_max*T : 0.};
        eos.fixStrangeness(x);
        Thermo o;
        eos.thermo(x, o);
        const double e = EosQ5::energy(x, o), d[3] = {o.g[iB]/HC3, o.g[iQ]/HC3, o.g[i5]/HC3};
        double dp_de, dp_dn[NVAR], cs2, y[NVAR];
        const double target[NVAR] = {e, o.g[iB], o.g[iQ], eos.strangeness_neutral ? 0. : o.g[iS], o.g[i5]};
        for (int a = 0; a < NVAR; a++) y[a] = x[a];
        if (!invt.solve(target, y)) continue;
        if (!eos.pressureDerivatives(x, o, invt.on, dp_de, dp_dn, cs2)) continue;
        TableQ5Point w;
        const auto t1 = std::chrono::steady_clock::now();
        t.interpolate(e/hc4, d, w);
        time_table += seconds(t1);
        if (w.fit_BQ < 1. || w.fit_5 < 1.) continue;
        eT.push_back(std::fabs(w.T*HBARC - T));
        eP.push_back(std::fabs(w.p*hc4/o.p - 1.)*100.);
        eB.push_back(std::fabs(w.mu[0]*HBARC - x[iB]));
        eQ.push_back(std::fabs(w.mu[1]*HBARC - x[iQ]));
        e5.push_back(std::fabs(w.mu[2]*HBARC - x[i5]));
        eC.push_back(std::fabs(w.cs2 - cs2));
        eD.push_back(std::fabs(w.dp_de - dp_de));
        eS.push_back(std::fabs(w.s*HC3/o.g[iT] - 1.)*100.);
    }
    std::cout << "3. Table against the EoS, " << eT.size() << " points with 110 < T < 510 MeV (median and 95 %):\n";
    auto line = [&](const char* name, const std::vector<double>& v, const char* unit) {
        std::cout << "   " << name << ": " << percentile(v, 0.5) << " and " << percentile(v, 0.95) << " " << unit << "\n";
    };
    line("T", eT, "MeV"); line("p", eP, "%"); line("s", eS, "%"); line("mu_B", eB, "MeV"); line("mu_Q", eQ, "MeV");
    line("mu_5", e5, "MeV"); line("cs2", eC, ""); line("dp/de", eD, "");
    good = good && percentile(eP, 0.95) < 0.5 && percentile(eT, 0.95) < 0.5;

    // 4. in the cold fluid almost no n_5 fits, and an n_5 that does not fit must leave p and mu_B as they are
    if (with5 && eos.baseline == EosQ5::BEST) {
        double worst_p = 0., worst_mu = 0.;
        int points = 0;
        for (int k = 0; k < 20000; k++) {
            const double T = 50. + 20.*rnd();
            double x[NVAR] = {T, 0.95*eos.muB_max*rnd(), withQ ? 0.4*(2*rnd() - 1)*T : 0., 0., 0.};
            eos.fixStrangeness(x);
            Thermo o;
            eos.thermo(x, o);
            const double e = EosQ5::energy(x, o), n5 = 0.1*rnd()*o.g[iT]/HC3;
            const double target[NVAR] = {e, o.g[iB], o.g[iQ], eos.strangeness_neutral ? 0. : o.g[iS], 0.};
            double y[NVAR];
            if (e < std::exp(t.lo[0])*GEV_FM3 || !invt.solveOrProject(target, y).all()) continue;
            const double d0[3] = {o.g[iB]/HC3, o.g[iQ]/HC3, 0.}, d1[3] = {d0[0], d0[1], n5};
            TableQ5Point w0, w1;
            t.interpolate(e/hc4, d0, w0);
            t.interpolate(e/hc4, d1, w1);
            if (w0.fit_BQ < 1.) continue;
            points++;
            worst_p = std::max(worst_p, std::fabs(w1.p/w0.p - 1.)*100.);
            worst_mu = std::max(worst_mu, std::fabs(w1.mu[0] - w0.mu[0])*HBARC);
        }
        std::cout << "4. n_5 up to 0.1 s added to " << points << " points with 50 < T < 70 MeV: largest change " << worst_p
                  << " % in p and " << worst_mu << " MeV in mu_B\n";
        if (eos.description.find("chi5 lattice") != std::string::npos) good = good && worst_p < 0.5 && worst_mu < 1.;
    }
    std::cout << (good ? "\nOK\n" : "\nFAILED\n");
    return good ? 0 : 1;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 3) return usage(argv[0]);
    try {
        const Param par(argv[1]);
        const EosQ5 eos(par);
        const std::string command = argv[2];
        auto arg = [&](int k) { return argc > k ? std::string(argv[k]) : std::string(); };
        if (command == "table" && argc > 3) return writeTable(eos, par, arg(3));
        if (command == "table2d" && argc > 3) return writeTable2D(eos, arg(3));
        if (command == "eval" && argc > 4) return evaluate(eos, arg(3), arg(4), arg(5));
        if (command == "check") return check(eos, arg(3));
    } catch (const std::exception& e) {
        std::cerr << "EoS_Q5: " << e.what() << "\n";
        return 1;
    }
    return usage(argv[0]);
}
