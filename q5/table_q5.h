#ifndef TABLE_Q5_H_
#define TABLE_Q5_H_

// Table of the equation of state in (e, n_B, n_Q, n_5), with multilinear interpolation.
// The same file is used by BEST_EOS_Q5, which writes and tests the table, and by PRAIA, which reads it.
//
// Everything in the table is dimensionless, in units hbar = c = k_B = 1:
//   axes      ln(e [GeV/fm^3]),  t_X = y_X/Y_X(e) with y_X = n_X/e^{3/4}, for X = B, Q, 5
//   columns   p/e, T/e^{1/4}, c_s^2, mu_B/e^{1/4}, mu_Q/e^{1/4}, mu_5/e^{1/4}, fit_BQ, fit_5
// Y_X(e) is slightly above the largest y_X that the equation of state allows at that energy density, so the
// points follow the domain. The ratios change slowly, which keeps the table small, and the position in the
// table is found directly, without a search.
//
// Symmetries: p(n_B, n_Q, n_5) = p(-n_B, -n_Q, n_5) = p(n_B, n_Q, -n_5), so only n_B >= 0 and
// n_5 >= 0 are stored. An axis with one point is an ignored charge.
//
// fit_BQ = fit_5 = 1 where the equation of state has a solution in its domain. Elsewhere the state is that of
// the densities fit_BQ n_B, fit_BQ n_Q and fit_5 n_5, the largest that fit at that energy density. n_5 is the
// first to be reduced, and n_B and n_Q are reduced only if they do not fit with n_5 = 0.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct TableQ5Point {           // units of fm
    double p, T, s, cs2;
    double fit_BQ, fit_5;       // parts of n_B, n_Q and of n_5 that the state has
    double mu[3];               // B, Q, 5
    double dp_de, dT_de, dmu_de[3];
    double dp_dn[3], dT_dn[3], dmu_dn[3][3];    // dmu_dn[a][b] = d mu_a/d n_b
};

class TableQ5 {
public:
    static constexpr int NQ = 8;
    enum { P = 0, TEMP = 1, CS2 = 2, MUB = 3, MUQ = 4, MU5 = 5, FIT_BQ = 6, FIT_5 = 7 };
    static constexpr double hbarc_GeV = 0.1973269804;

    int n[4] = {1, 1, 1, 1};                    // points in ln e, t_B, t_Q, t_5
    double lo[4] = {0, 0, -1, 0}, hi[4] = {0, 1, 1, 1};
    std::vector<double> ymax[3];                // Y_X at the points in ln e
    std::string comment;
    std::vector<float> data;                    // [ln e][t_B][t_Q][t_5][column]

    double step(int a) const { return n[a] > 1 ? (hi[a] - lo[a])/(n[a] - 1) : 1.; }
    size_t nodes() const { return size_t(n[0])*n[1]*n[2]*n[3]; }
    float* node(size_t k) { return &data[k*NQ]; }

    void write(const std::string& path) const {
        std::ofstream f(path, std::ios::binary);
        if (!f) throw std::runtime_error("cannot write " + path);
        f << "EOS_Q5 2\n";
        std::istringstream lines(comment);
        for (std::string line; std::getline(lines, line);) f << "# " << line << "\n";
        f.precision(17);
        f << "points " << n[0] << " " << n[1] << " " << n[2] << " " << n[3] << "\n";
        f << "ln_e " << lo[0] << " " << hi[0] << "\n";
        const char* name[3] = {"Y_B", "Y_Q", "Y_5"};
        for (int a = 0; a < 3; a++) {
            f << name[a];
            for (double y : ymax[a]) f << " " << y;
            f << "\n";
        }
        f << "columns p/e T/e^0.25 cs2 muB/e^0.25 muQ/e^0.25 mu5/e^0.25 fit_BQ fit_5\n";
        f << "data float32\n";
        f.write(reinterpret_cast<const char*>(data.data()), std::streamsize(data.size()*sizeof(float)));
        if (!f) throw std::runtime_error("error while writing " + path);
    }

    void read(const std::string& path) {
        std::ifstream f(path, std::ios::binary);
        if (!f) throw std::runtime_error("cannot open the table " + path);
        std::string line, key;
        std::getline(f, line);
        if (line.rfind("EOS_Q5 2", 0) != 0) throw std::runtime_error(path + " is not a table of this version of BEST_EOS_Q5");
        const std::string name[3] = {"Y_B", "Y_Q", "Y_5"};
        bool ok = false;
        while (std::getline(f, line)) {
            std::istringstream is(line);
            is >> key;
            if (key == "#") { comment += line.substr(std::min<size_t>(2, line.size())) + "\n"; continue; }
            if (key == "points") { if (!(is >> n[0] >> n[1] >> n[2] >> n[3])) break; continue; }
            if (key == "ln_e") is >> lo[0] >> hi[0];
            for (int a = 0; a < 3; a++) if (key == name[a]) { ymax[a].clear(); for (double y; is >> y;) ymax[a].push_back(y); }
            if (key == "data") { ok = true; break; }
        }
        if (!ok || n[0] < 2 || n[1] < 1 || n[2] < 1 || n[3] < 1 || !(hi[0] > lo[0])) throw std::runtime_error("invalid header in " + path);
        for (int a = 0; a < 3; a++) {
            if (int(ymax[a].size()) != n[0]) throw std::runtime_error("invalid axis " + name[a] + " in " + path);
            for (double y : ymax[a]) if (!(y > 0.)) throw std::runtime_error("invalid axis " + name[a] + " in " + path);
        }
        data.resize(nodes()*NQ);
        f.read(reinterpret_cast<char*>(data.data()), std::streamsize(data.size()*sizeof(float)));
        if (size_t(f.gcount()) != data.size()*sizeof(float)) throw std::runtime_error(path + " is truncated");
        for (float v : data) if (!std::isfinite(v)) throw std::runtime_error(path + " has invalid values");
    }

    // e in fm^-4 and densities in fm^-3. Below and above the range in e the ratios keep their values at
    // the ends of the table, which is a conformal continuation. Beyond t_X = 1 the state is that of t_X = 1.
    void interpolate(double e, const double (&dens)[3], TableQ5Point& o) const {
        e = std::isfinite(e) ? std::max(e, 1e-14) : 1e-14;
        const double e14 = std::sqrt(std::sqrt(e)), e34 = e/e14;

        const double sBQ = dens[0] < 0. ? -1. : 1., s5 = dens[2] < 0. ? -1. : 1.;
        const double flip[3] = {sBQ, sBQ, s5};
        const size_t stride[4] = {size_t(n[1])*n[2]*n[3], size_t(n[2])*n[3], size_t(n[3]), 1};
        double w[4] = {0,0,0,0}, inv[4] = {0,0,0,0};

        const double x0 = std::log(e*hbarc_GeV), h0 = step(0), x = std::min(std::max(x0, lo[0]), hi[0]);
        const int i0 = std::min(int((x - lo[0])/h0), n[0] - 2);
        w[0] = (x - lo[0])/h0 - i0;
        inv[0] = (x0 < lo[0] || x0 > hi[0]) ? 0. : 1./h0;    // no dependence on ln e outside of the table
        size_t base = i0*stride[0];

        double y[3] = {0,0,0}, t[3] = {0,0,0}, Y[3], dlnY[3];
        for (int a = 0; a < 3; a++) {
            Y[a] = ymax[a][i0] + w[0]*(ymax[a][i0+1] - ymax[a][i0]);
            dlnY[a] = (ymax[a][i0+1] - ymax[a][i0])*inv[0]/Y[a];
            if (n[a+1] < 2) continue;                        // charge that is not in the table
            const double v = std::isfinite(dens[a]) ? flip[a]*dens[a]/(e34*Y[a]) : 0., h = step(a+1);
            t[a] = std::min(std::max(v, lo[a+1]), hi[a+1]);
            y[a] = t[a]*Y[a];
            const int i = std::min(int((t[a] - lo[a+1])/h), n[a+1] - 2);
            w[a+1] = (t[a] - lo[a+1])/h - i;
            inv[a+1] = (v < lo[a+1] || v > hi[a+1]) ? 0. : 1./h;
            base += i*stride[a+1];
        }

        double f[NQ], g[NQ][4];
        reduce(base, stride, w, inv, f, g);
        for (int q = 0; q < NQ; q++) for (int a = 0; a < 3; a++) {      // from (ln e, t) to (ln e, y)
            g[q][0] -= t[a]*dlnY[a]*g[q][a+1];
            g[q][a+1] /= Y[a];
        }

        // value = e^power f(ln e, y), with y_X = n_X/e^{3/4}
        auto de = [&](int q, double power) {
            return power*f[q] + g[q][0] - 0.75*(y[0]*g[q][1] + y[1]*g[q][2] + y[2]*g[q][3]);
        };
        o.p = e*f[P];
        o.T = e14*f[TEMP];
        o.cs2 = f[CS2];
        o.fit_BQ = f[FIT_BQ];
        o.fit_5 = f[FIT_5];
        o.dp_de = de(P, 1.);
        o.dT_de = de(TEMP, 0.25)/e34;
        for (int b = 0; b < 3; b++) {
            o.dp_dn[b] = flip[b]*e14*g[P][b+1];
            o.dT_dn[b] = flip[b]*g[TEMP][b+1]/(e14*e14);
        }
        double mun = 0.;
        for (int a = 0; a < 3; a++) {
            const int q = MUB + a;
            o.mu[a] = flip[a]*e14*f[q];
            o.dmu_de[a] = flip[a]*de(q, 0.25)/e34;
            for (int b = 0; b < 3; b++) o.dmu_dn[a][b] = flip[a]*flip[b]*g[q][b+1]/(e14*e14);
            mun += f[q]*y[a]*(a < 2 ? o.fit_BQ : o.fit_5);
        }
        // e + p = T s + sum mu_X n_X, with the densities of the state that is in the table
        o.s = e34*std::max(0., 1. + f[P] - mun)/std::max(f[TEMP], 1e-30);
    }

private:
    // Multilinear interpolation and its derivatives in the four coordinates of the table
    void reduce(size_t base, const size_t (&stride)[4], const double (&w)[4], const double (&inv)[4],
                double (&f)[NQ], double (&g)[NQ][4]) const {
        const float* corner[16];
        int nc = 0;
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) for (int k = 0; k < 2; k++) for (int l = 0; l < 2; l++)
            corner[nc++] = &data[(base + (n[0] > 1 ? i*stride[0] : 0) + (n[1] > 1 ? j*stride[1] : 0)
                                       + (n[2] > 1 ? k*stride[2] : 0) + (n[3] > 1 ? l*stride[3] : 0))*NQ];
        for (int q = 0; q < NQ; q++) {
            double a[8], a3[8];
            for (int m = 0; m < 8; m++) {
                const double v0 = corner[2*m][q], d = corner[2*m+1][q] - v0;
                a[m] = v0 + w[3]*d; a3[m] = d;
            }
            double b[4], b2[4], b3[4];
            for (int m = 0; m < 4; m++) {
                b2[m] = a[2*m+1] - a[2*m];
                b[m] = a[2*m] + w[2]*b2[m];
                b3[m] = a3[2*m] + w[2]*(a3[2*m+1] - a3[2*m]);
            }
            double c[2], c1[2], c2[2], c3[2];
            for (int m = 0; m < 2; m++) {
                c1[m] = b[2*m+1] - b[2*m];
                c[m] = b[2*m] + w[1]*c1[m];
                c2[m] = b2[2*m] + w[1]*(b2[2*m+1] - b2[2*m]);
                c3[m] = b3[2*m] + w[1]*(b3[2*m+1] - b3[2*m]);
            }
            f[q] = c[0] + w[0]*(c[1] - c[0]);
            g[q][0] = (c[1] - c[0])*inv[0];
            g[q][1] = (c1[0] + w[0]*(c1[1] - c1[0]))*inv[1];
            g[q][2] = (c2[0] + w[0]*(c2[1] - c2[0]))*inv[2];
            g[q][3] = (c3[0] + w[0]*(c3[1] - c3[0]))*inv[3];
        }
    }
};

#endif // TABLE_Q5_H_
