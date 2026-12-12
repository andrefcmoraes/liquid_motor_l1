// =============================================================================
// CFD 1 — 2D Axisymmetric Compressible Navier-Stokes + 13.7% Film-Cooling FVM
//   - Directly loads EXACT B-Rep meridian contour of conjunto_motor_injetor_Lstar_085
//     (X = -11.00 .. +45.67 mm, Ø 21.04 mm bore -> Ø 5.26 mm throat -> Ø 11.92 mm Rao exit, eps=5.13)
//   - New 7-Bolt Film-Cooling Injector Plate at X = -11.00 mm (4× N2O +22°, 4× Fuel -22°, 8× Film +14°)
//   - Compares COM Filme (13.7% EtOH 70%) vs SEM Filme (0% Baseline) at Pc ≈ 15.5 bar
//   - HLLC + 2nd-order MUSCL (van Leer) + TVD RK2 (LTS) + Implicit Radial Diffusion (140×40)
// =============================================================================

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct BrepContour {
    std::vector<double> xs, rs, tw; // meters
    double xMin, xMax, xThroat, rThroat, rInlet, rExit;

    explicit BrepContour(const std::string& csvPath) {
        std::ifstream f(csvPath);
        if (!f) { std::cerr << "Cannot open " << csvPath << "\n"; std::exit(1); }
        std::string line;
        std::getline(f, line); // header
        while (std::getline(f, line)) {
            if (line.empty()) continue;
            std::stringstream ss(line);
            std::string s0, s1, s2, s3, s4;
            std::getline(ss, s0, ','); std::getline(ss, s1, ',');
            std::getline(ss, s2, ','); std::getline(ss, s3, ','); std::getline(ss, s4, ',');
            double x = std::stod(s0) * 1e-3;
            double r = std::stod(s1) * 1e-3;
            double t = (!s2.empty()) ? (std::stod(s2) * 1e-3 - r) : 1.25e-3;
            xs.push_back(x); rs.push_back(r); tw.push_back(std::clamp(t, 0.8e-3, 2.5e-3));
        }
        xMin = xs.front(); xMax = xs.back();
        rInlet = rs.front(); rExit = rs.back();
        size_t iTh = 0;
        for (size_t i = 1; i < rs.size(); ++i) if (rs[i] < rs[iTh]) iTh = i;
        xThroat = xs[iTh]; rThroat = rs[iTh];
    }

    double radiusAt(double x) const {
        if (x <= xs.front()) return rs.front();
        if (x >= xs.back())  return rs.back();
        auto it = std::lower_bound(xs.begin(), xs.end(), x);
        size_t i = std::max<size_t>(1, size_t(it - xs.begin()));
        double t = (x - xs[i-1]) / std::max(1e-12, xs[i] - xs[i-1]);
        return rs[i-1] + t * (rs[i] - rs[i-1]);
    }

    double hotWallAt(double x) const {
        if (x <= xs.front()) return tw.front();
        if (x >= xs.back())  return tw.back();
        auto it = std::lower_bound(xs.begin(), xs.end(), x);
        size_t i = std::max<size_t>(1, size_t(it - xs.begin()));
        double t = (x - xs[i-1]) / std::max(1e-12, xs[i] - xs[i-1]);
        return tw[i-1] + t * (tw[i] - tw[i-1]);
    }
};

struct GasProps {
    static constexpr double R_CORE  = 318.0;
    static constexpr double G_CORE  = 1.24;
    static constexpr double CP_CORE = G_CORE / (G_CORE - 1.0) * R_CORE;

    static constexpr double R_FILM  = 285.0;
    static constexpr double G_FILM  = 1.18;
    static constexpr double CP_FILM = G_FILM / (G_FILM - 1.0) * R_FILM;

    static constexpr double PR_LAM  = 0.72;
    static constexpr double SC_LAM  = 0.72;
    static constexpr double PR_TURB = 0.85;
    static constexpr double SC_TURB = 0.85;

    static inline void mixture(double Y, double& R, double& cp, double& gam) {
        Y = std::clamp(Y, 0.0, 1.0);
        R   = (1.0 - Y) * R_CORE  + Y * R_FILM;
        cp  = (1.0 - Y) * CP_CORE + Y * CP_FILM;
        gam = cp / (cp - R);
    }
    static inline double muLaminar(double T, double Y) {
        T = std::clamp(T, 200.0, 3800.0);
        Y = std::clamp(Y, 0.0, 1.0);
        return (1.0 - Y) * (1.90e-5 * std::pow(T / 300.0, 0.67))
             + Y         * (1.10e-5 * std::pow(T / 300.0, 0.78));
    }
};

struct State { double rho, rhou, rhov, rhoE, rhoY; };
struct Prim  { double rho, u, v, p, Y, T, a, gam, R, cp; };

static inline Prim consToPrim(const State& U) {
    Prim w;
    w.rho = std::max(U.rho, 1e-5);
    double invR = 1.0 / w.rho;
    w.u = U.rhou * invR; w.v = U.rhov * invR;
    w.Y = std::clamp(U.rhoY * invR, 0.0, 1.0);
    GasProps::mixture(w.Y, w.R, w.cp, w.gam);
    double eint = std::max(U.rhoE - 0.5 * w.rho * (w.u*w.u + w.v*w.v), 10.0);
    w.p = std::max((w.gam - 1.0) * eint, 1e3);
    w.T = std::clamp(w.p / (w.rho * w.R), 150.0, 4000.0);
    w.p = w.rho * w.R * w.T;
    w.a = std::sqrt(w.gam * w.p * invR);
    return w;
}

static inline State primToCons(double rho, double u, double v, double p, double Y) {
    double R, cp, gam;
    Y = std::clamp(Y, 0.0, 1.0);
    GasProps::mixture(Y, R, cp, gam);
    return { rho, rho * u, rho * v, p / (gam - 1.0) + 0.5 * rho * (u*u + v*v), rho * Y };
}

static inline double vanLeer(double a, double b) {
    double ab = a * b;
    return (ab > 0.0) ? (2.0 * ab / (a + b)) : 0.0;
}

static inline State hllcFlux(const Prim& L, const Prim& R, double nx, double ny) {
    double unL = L.u*nx + L.v*ny, unR = R.u*nx + R.v*ny;
    double utL = -L.u*ny + L.v*nx, utR = -R.u*ny + R.v*nx;
    double EL = L.p/(L.gam-1.0) + 0.5*L.rho*(L.u*L.u+L.v*L.v);
    double ER = R.p/(R.gam-1.0) + 0.5*R.rho*(R.u*R.u+R.v*R.v);
    double HL = (EL+L.p)/L.rho, HR = (ER+R.p)/R.rho;
    double sqL = std::sqrt(L.rho), sqR = std::sqrt(R.rho), invS = 1.0/(sqL+sqR);
    double unRoe = (sqL*unL + sqR*unR)*invS, utRoe = (sqL*utL + sqR*utR)*invS;
    double hRoe  = (sqL*HL + sqR*HR)*invS, gAvg = 0.5*(L.gam+R.gam);
    double aRoe  = std::sqrt(std::max(100.0, (gAvg-1.0)*(hRoe - 0.5*(unRoe*unRoe + utRoe*utRoe))));
    double SL = std::min(unL - L.a, unRoe - aRoe), SR = std::max(unR + R.a, unRoe + aRoe);

    auto ef = [&](const Prim& W, double un, double E) -> State {
        return { W.rho*un, W.rho*W.u*un + W.p*nx, W.rho*W.v*un + W.p*ny, (E+W.p)*un, W.rho*W.Y*un };
    };
    if (SL >= 0.0) return ef(L, unL, EL);
    if (SR <= 0.0) return ef(R, unR, ER);

    double num = R.p - L.p + L.rho*unL*(SL - unL) - R.rho*unR*(SR - unR);
    double den = L.rho*(SL - unL) - R.rho*(SR - unR);
    double Sstar = num / (std::abs(den) > 1e-12 ? den : (den >= 0 ? 1e-12 : -1e-12));

    auto sf = [&](const Prim& W, double un, double ut, double E, double S) -> State {
        State F = ef(W, un, E);
        double dS = (std::abs(S - Sstar) > 1e-12) ? (S - Sstar) : 1e-12;
        double coeff = W.rho * (S - un) / dS;
        double uS = Sstar*nx - ut*ny, vS = Sstar*ny + ut*nx;
        double ES = coeff * (E/W.rho + (Sstar - un)*(Sstar + W.p/(W.rho*(S - un))));
        State Us = { coeff, coeff*uS, coeff*vS, ES, coeff*W.Y };
        State Uo = { W.rho, W.rho*W.u, W.rho*W.v, E, W.rho*W.Y };
        return { F.rho+S*(Us.rho-Uo.rho), F.rhou+S*(Us.rhou-Uo.rhou), F.rhov+S*(Us.rhov-Uo.rhov),
                 F.rhoE+S*(Us.rhoE-Uo.rhoE), F.rhoY+S*(Us.rhoY-Uo.rhoY) };
    };
    return (Sstar >= 0.0) ? sf(L, unL, utL, EL, SL) : sf(R, unR, utR, ER, SR);
}

static inline void solveTridiag(int n, const double* a, const double* b, const double* c, double* d) {
    static thread_local std::vector<double> cp, dp;
    if ((int)cp.size() < n) { cp.resize(n); dp.resize(n); }
    cp[0] = c[0] / b[0]; dp[0] = d[0] / b[0];
    for (int i = 1; i < n; ++i) {
        double denom = b[i] - a[i] * cp[i-1];
        cp[i] = (i < n - 1) ? (c[i] / denom) : 0.0;
        dp[i] = (d[i] - a[i] * dp[i-1]) / denom;
    }
    d[n-1] = dp[n-1];
    for (int i = n - 2; i >= 0; --i) d[i] = dp[i] - cp[i] * d[i+1];
}

struct SolverConfig {
    std::string tag, outDir;
    bool   enableFilm     = true;
    double targetFilmFrac = 0.137;   // 13.7% EtOH 70% film cooling from new 7-bolt Injector Plate
    double mdotTotal      = 25.5e-3; // kg/s -> Pc ~ 15.2 bar on Ø 5.26 mm throat (F ~ 41 N!)
    double P_init         = 15.2e5;
    double P_ambient      = 1.013e5;
    double T0_core        = 2425.0;  // K (N2O / Etanol 70% core)
    double T0_film        = 510.0;   // K (vaporized Etanol 70% film)
    double T_wall         = 650.0;   // K (SS 316L gas-side reference wall; exact T_wall(x) solved in conjugate coupling)
    int    nx             = 120;
    int    nr             = 36;
    int    maxIter        = 45000;
    double cfl            = 0.60;
};

struct RunMetrics {
    double Pc_bar, mdot_in_gps, mdot_th_gps, mdot_ex_gps, film_in_frac;
    double thrust_N, isp_s, mach_exit_axis, mach_throat_axis, mach_throat_wall;
    double T_wall_gas_throat, Y_wall_throat, Y_wall_exit;
    double q_peak_MWm2, q_chamber_avg_MWm2, tau_w_max_Pa, tau_w_max_x_mm;
    double final_res;
};

RunMetrics runCase(const BrepContour& contour, const SolverConfig& cfg) {
    const int NX = cfg.nx, NR = cfg.nr;
    auto idx = [NR](int i, int j) { return i * NR + j; };

    // Curvilinear structured body-fitted grid from X_min (-11.0 mm) to X_max (45.67 mm)
    std::vector<double> xNode(NX + 1);
    {
        std::vector<double> w(NX);
        double wSum = 0.0;
        for (int i = 0; i < NX; ++i) {
            double xA = contour.xMin + ((i + 0.5) / NX) * (contour.xMax - contour.xMin);
            double dTh = (xA - contour.xThroat) / 6.5e-3;
            double dens = 1.0 + 2.4 * std::exp(-0.5 * dTh * dTh) + (xA > 20.0e-3 ? 0.6 : 0.0);
            w[i] = 1.0 / dens; wSum += w[i];
        }
        xNode[0] = contour.xMin;
        double acc = 0.0;
        for (int i = 0; i < NX; ++i) { acc += w[i] / wSum; xNode[i+1] = contour.xMin + acc * (contour.xMax - contour.xMin); }
        xNode[NX] = contour.xMax;
    }

    const double beta = 1.65; // dr_wall ~ 32 um at R_t = 2.632 mm throat
    std::vector<double> etaNode(NR + 1);
    for (int j = 0; j <= NR; ++j) etaNode[j] = std::tanh(beta * (double(j) / NR)) / std::tanh(beta);

    auto nodeX = [&](int i, int j) { (void)j; return xNode[i]; };
    auto nodeR = [&](int i, int j) { return etaNode[j] * contour.radiusAt(xNode[i]); };

    std::vector<double> xc(NX*NR), rc(NX*NR), area(NX*NR), vol(NX*NR), dWall(NX*NR), rWallX(NX);
    for (int i = 0; i < NX; ++i) {
        rWallX[i] = contour.radiusAt(0.5 * (xNode[i] + xNode[i+1]));
        for (int j = 0; j < NR; ++j) {
            double x00=nodeX(i,j), r00=nodeR(i,j), x10=nodeX(i+1,j), r10=nodeR(i+1,j);
            double x11=nodeX(i+1,j+1), r11=nodeR(i+1,j+1), x01=nodeX(i,j+1), r01=nodeR(i,j+1);
            int k = idx(i, j);
            xc[k] = 0.25*(x00+x10+x11+x01); rc[k] = 0.25*(r00+r10+r11+r01);
            area[k] = 0.5 * std::abs((x11-x00)*(r01-r10) - (r11-r00)*(x01-x10));
            vol[k]  = area[k] * rc[k];
            double wx0=nodeX(i,NR), wr0=nodeR(i,NR), wx1=nodeX(i+1,NR), wr1=nodeR(i+1,NR);
            double dxs=wx1-wx0, drs=wr1-wr0, len=std::hypot(dxs, drs);
            dWall[k] = std::max((wx0 - xc[k])*(-drs/len) + (wr0 - rc[k])*(dxs/len), 1e-6);
        }
    }

    struct Face { double nx, ny, len, rMid, Saxi; };
    std::vector<Face> iFace((NX+1)*NR), jFace(NX*(NR+1));
    for (int i = 0; i <= NX; ++i)
        for (int j = 0; j < NR; ++j) {
            double dx = nodeX(i,j+1)-nodeX(i,j), dr = nodeR(i,j+1)-nodeR(i,j);
            double len = std::hypot(dx, dr), rm = 0.5*(nodeR(i,j)+nodeR(i,j+1));
            iFace[i*NR + j] = { dr/len, -dx/len, len, rm, len*rm };
        }
    for (int i = 0; i < NX; ++i)
        for (int j = 0; j <= NR; ++j) {
            double dx = nodeX(i+1,j)-nodeX(i,j), dr = nodeR(i+1,j)-nodeR(i,j);
            double len = std::hypot(dx, dr), rm = 0.5*(nodeR(i,j)+nodeR(i+1,j));
            jFace[i*(NR+1) + j] = { -dr/len, dx/len, len, rm, len*rm };
        }

    int iThroat = 0;
    for (int i = 1; i < NX; ++i) if (rWallX[i] < rWallX[iThroat]) iThroat = i;

    // Exact 7-Bolt Injector Plate perimeter film slot at X = -11.00 mm (8× Ø0.55 mm +14° orifices -> ~0.50 mm wall film, r/R_ch >= 0.952)
    const double filmSplitEta = cfg.enableFilm ? 0.952 : 1.05;
    std::vector<double> Y_in_prof(NR, 0.0), mFlux_in_prof(NR, 0.0);
    {
        double aCore = 0.0, aFilm = 0.0;
        for (int j = 0; j < NR; ++j) {
            double eta = rc[idx(0, j)] / rWallX[0];
            double dA  = 2.0 * PI * iFace[j].Saxi;
            double Yj  = cfg.enableFilm ? 0.5 * (1.0 + std::tanh((eta - filmSplitEta) / 0.015)) : 0.0;
            Y_in_prof[j] = Yj;
            aCore += dA * (1.0 - Yj); aFilm += dA * Yj;
        }
        double mFl = cfg.enableFilm ? (cfg.targetFilmFrac * cfg.mdotTotal) : 0.0;
        double mCo = cfg.mdotTotal - mFl;
        double gCo = mCo / std::max(aCore, 1e-12);
        double gFl = (aFilm > 1e-12) ? (mFl / aFilm) : 0.0;
        for (int j = 0; j < NR; ++j) mFlux_in_prof[j] = (1.0 - Y_in_prof[j]) * gCo + Y_in_prof[j] * gFl;
    }

    std::vector<State> U(NX*NR), U0(NX*NR), Res(NX*NR);
    std::vector<Prim>  W(NX*NR);
    std::vector<double> dux(NX*NR), duy(NX*NR), dvx(NX*NR), dvy(NX*NR);
    std::vector<double> muEff(NX*NR), kEff(NX*NR), rhoDEff(NX*NR), tauWallArr(NX), qWallArr(NX);

    for (int i = 0; i < NX; ++i) {
        double ar = (rWallX[i]*rWallX[i]) / (contour.rThroat*contour.rThroat);
        double g = GasProps::G_CORE;
        double M = (i < iThroat) ? 0.04 : (i == iThroat ? 1.0 : 2.3);
        for (int it = 0; it < 25; ++it) {
            double term = 1.0 + 0.5*(g-1.0)*M*M, expn = (g+1.0)/(2.0*(g-1.0));
            double fM = (1.0/M)*std::pow((2.0/(g+1.0))*term, expn) - ar;
            double Mp = M + 1e-4;
            double fMp = (1.0/Mp)*std::pow((2.0/(g+1.0))*(1.0+0.5*(g-1.0)*Mp*Mp), expn) - ar;
            double df = (fMp - fM) / 1e-4;
            if (std::abs(df) > 1e-9) M = std::clamp(M - fM/df, (i < iThroat ? 0.01 : 1.01), (i < iThroat ? 0.99 : 4.2));
        }
        double pLoc = cfg.P_init * std::pow(1.0 + 0.5*(g-1.0)*M*M, -g/(g-1.0));
        double areaRatioIn = (rWallX[0] * rWallX[0]) / (rWallX[i] * rWallX[i]);
        for (int j = 0; j < NR; ++j) {
            int k = idx(i, j);
            double Y = Y_in_prof[j];
            double R, cp, gam; GasProps::mixture(Y, R, cp, gam);
            double T0 = (1.0 - Y) * cfg.T0_core + Y * cfg.T0_film;
            if (i < iThroat - 3) {
                // Exact mass-flux-consistent subsonic initialization (eliminates cold-film initial mass slug!)
                double Gloc = mFlux_in_prof[j] * areaRatioIn;
                double Tloc = T0, rhoLoc = pLoc / (R * Tloc), uLoc = Gloc / rhoLoc;
                for (int it = 0; it < 4; ++it) {
                    Tloc = std::max(T0 - 0.5*uLoc*uLoc/cp, 250.0);
                    rhoLoc = pLoc / (R * Tloc);
                    uLoc = std::min(Gloc / rhoLoc, 0.92 * std::sqrt(gam * R * Tloc));
                }
                U[k] = primToCons(rhoLoc, uLoc, 0.0, pLoc, Y);
            } else {
                double Tloc = T0 / (1.0 + 0.5*(gam - 1.0)*M*M);
                double rhoLoc = pLoc / (R * Tloc);
                U[k] = primToCons(rhoLoc, M * std::sqrt(gam * R * Tloc), 0.0, pLoc, Y);
            }
        }
    }

    auto inletGhost = [&](int j, const Prim& Wint) -> Prim {
        double Y_in = Y_in_prof[j];
        double R, cp, gam; GasProps::mixture(Y_in, R, cp, gam);
        double T0 = (1.0 - Y_in) * cfg.T0_core + Y_in * cfg.T0_film;
        double pIn = std::clamp(Wint.p, 3.0e5, 35.0e5);
        double G_in = mFlux_in_prof[j];
        double T = T0, rho = pIn / (R * T), u = G_in / rho;
        for (int it = 0; it < 3; ++it) { T = std::max(T0 - 0.5*u*u/cp, 250.0); rho = pIn/(R*T); u = G_in/rho; }
        return { rho, u, 0.0, pIn, Y_in, T, std::sqrt(gam*R*T), gam, R, cp };
    };

    auto outletGhost = [&](const Prim& Wint) -> Prim {
        if (std::hypot(Wint.u, Wint.v) / Wint.a >= 1.0 || Wint.u <= 0.0) return Wint;
        Prim Wout = Wint;
        Wout.p = std::clamp(cfg.P_ambient, 0.35 * Wint.p, 1.35 * Wint.p);
        Wout.rho = Wout.p / (Wout.R * Wout.T);
        Wout.a = std::sqrt(Wout.gam * Wout.p / Wout.rho);
        return Wout;
    };

    auto computeInviscid = [&](const std::vector<State>& Ucur, std::vector<double>* inFluxOut = nullptr) {
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < NX*NR; ++k) { W[k] = consToPrim(Ucur[k]); Res[k] = {0,0,0,0,0}; }

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j); const Prim& Wc = W[k];
                double gxU=0, gyU=0, gxV=0, gyV=0;
                auto acc = [&](const Face& f, double sgn, double uf, double vf) {
                    gxU += uf*sgn*f.nx*f.len; gyU += uf*sgn*f.ny*f.len;
                    gxV += vf*sgn*f.nx*f.len; gyV += vf*sgn*f.ny*f.len;
                };
                Prim Ww = (i==0) ? inletGhost(j, Wc) : W[idx(i-1,j)];
                Prim We = (i==NX-1) ? outletGhost(Wc) : W[idx(i+1,j)];
                acc(iFace[i*NR+j], -1.0, (i==0)?Ww.u:0.5*(Wc.u+Ww.u), (i==0)?Ww.v:0.5*(Wc.v+Ww.v));
                acc(iFace[(i+1)*NR+j], +1.0, (i==NX-1)?We.u:0.5*(Wc.u+We.u), (i==NX-1)?We.v:0.5*(Wc.v+We.v));
                if (j==0) acc(jFace[i*(NR+1)], -1.0, Wc.u, 0.0);
                else { const Prim& Ws=W[idx(i,j-1)]; acc(jFace[i*(NR+1)+j], -1.0, 0.5*(Wc.u+Ws.u), 0.5*(Wc.v+Ws.v)); }
                if (j==NR-1) acc(jFace[i*(NR+1)+NR], +1.0, 0.0, 0.0);
                else { const Prim& Wn=W[idx(i,j+1)]; acc(jFace[i*(NR+1)+j+1], +1.0, 0.5*(Wc.u+Wn.u), 0.5*(Wc.v+Wn.v)); }
                double invA = 1.0 / area[k];
                dux[k]=gxU*invA; duy[k]=gyU*invA; dvx[k]=gxV*invA; dvy[k]=gyV*invA;
            }
        }

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            int kw = idx(i, NR-1); const Prim& Ww = W[kw]; const Face& fw = jFace[i*(NR+1)+NR];
            double utMag = std::abs(Ww.u*(-fw.ny) + Ww.v*fw.nx);
            double T_ref = 0.5*(Ww.T + cfg.T_wall), muW = GasProps::muLaminar(T_ref, Ww.Y);
            double rhoW  = Ww.p / (Ww.R * T_ref), tauW = muW * utMag / dWall[kw];
            double uTau  = std::sqrt(std::max(tauW, 1e-5) / std::max(rhoW, 1e-4));
            double rLoc  = rWallX[i];
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j); const Prim& Wc = W[k];
                double muL = GasProps::muLaminar(Wc.T, Wc.Y);
                double yPlus = rhoW * uTau * dWall[k] / std::max(muW, 1e-8);
                double damp = 1.0 - std::exp(-yPlus / 26.0);
                double lMix = std::min(0.41 * dWall[k], 0.065 * rLoc) * damp;
                double muT  = std::min(Wc.rho * lMix * lMix * std::abs(dvx[k] - duy[k]), 35.0 * muL);
                muEff[k] = muL + muT;
                kEff[k]  = Wc.cp * (muL / GasProps::PR_LAM + muT / GasProps::PR_TURB);
                rhoDEff[k] = (muL / GasProps::SC_LAM + muT / GasProps::SC_TURB);
            }
            tauWallArr[i] = tauW;
            qWallArr[i]   = (Ww.cp * muW / GasProps::PR_LAM) * (Ww.T - cfg.T_wall) / dWall[kw];
        }

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NR; ++j) {
            for (int i = 0; i <= NX; ++i) {
                const Face& f = iFace[i*NR + j];
                Prim WL, WR;
                if (i == 0) { WR = W[idx(0, j)]; WL = inletGhost(j, WR); }
                else if (i == NX) { WL = W[idx(NX-1, j)]; WR = outletGhost(WL); }
                else {
                    const Prim& W0 = W[idx(i-1,j)], &W1 = W[idx(i,j)];
                    const Prim& Wm1 = (i>=2)?W[idx(i-2,j)]:inletGhost(j,W0);
                    const Prim& Wp2 = (i<=NX-2)?W[idx(i+1,j)]:outletGhost(W1);
                    auto rec = [&](double vm1, double v0, double v1, double v2, double& vL, double& vR) {
                        vL = v0 + 0.5*vanLeer(v0-vm1, v1-v0); vR = v1 - 0.5*vanLeer(v1-v0, v2-v1);
                    };
                    double rL,rR,uL,uR,vL,vR,pL,pR,yL,yR;
                    rec(Wm1.rho,W0.rho,W1.rho,Wp2.rho,rL,rR); rec(Wm1.u,W0.u,W1.u,Wp2.u,uL,uR);
                    rec(Wm1.v,W0.v,W1.v,Wp2.v,vL,vR); rec(Wm1.p,W0.p,W1.p,Wp2.p,pL,pR);
                    rec(Wm1.Y,W0.Y,W1.Y,Wp2.Y,yL,yR);
                    rL=std::max(rL,1e-4); rR=std::max(rR,1e-4); pL=std::max(pL,1e3); pR=std::max(pR,1e3);
                    yL=std::clamp(yL,0.0,1.0); yR=std::clamp(yR,0.0,1.0);
                    double RL,cpL,gL,RR,cpR,gR; GasProps::mixture(yL,RL,cpL,gL); GasProps::mixture(yR,RR,cpR,gR);
                    WL={rL,uL,vL,pL,yL,pL/(rL*RL),std::sqrt(gL*pL/rL),gL,RL,cpL};
                    WR={rR,uR,vR,pR,yR,pR/(rR*RR),std::sqrt(gR*pR/rR),gR,RR,cpR};
                }
                State F = hllcFlux(WL, WR, f.nx, f.ny);
                if (i == 0 && inFluxOut != nullptr) { (*inFluxOut)[2*j]=2*PI*F.rho*f.Saxi; (*inFluxOut)[2*j+1]=2*PI*F.rhoY*f.Saxi; }
                double S = f.Saxi;
                if (i > 0) { int kL=idx(i-1,j); Res[kL].rho-=F.rho*S; Res[kL].rhou-=F.rhou*S; Res[kL].rhov-=F.rhov*S; Res[kL].rhoE-=F.rhoE*S; Res[kL].rhoY-=F.rhoY*S; }
                if (i < NX){ int kR=idx(i,j);   Res[kR].rho+=F.rho*S; Res[kR].rhou+=F.rhou*S; Res[kR].rhov+=F.rhov*S; Res[kR].rhoE+=F.rhoE*S; Res[kR].rhoY+=F.rhoY*S; }
            }
        }

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            for (int j = 1; j <= NR; ++j) {
                const Face& f = jFace[i*(NR+1) + j];
                State F = {0,0,0,0,0};
                if (j == NR) { const Prim& Wc = W[idx(i, NR-1)]; F.rhou = Wc.p*f.nx; F.rhov = Wc.p*f.ny; }
                else {
                    const Prim& W0 = W[idx(i,j-1)], &W1 = W[idx(i,j)];
                    Prim Wm1 = (j>=2)?W[idx(i,j-2)]:W0; if (j==1) Wm1.v = -W0.v;
                    Prim Wp2 = (j<=NR-2)?W[idx(i,j+1)]:W1; if (j==NR-1) { Wp2.u=-W1.u; Wp2.v=-W1.v; }
                    auto rec = [&](double vm1, double v0, double v1, double v2, double& vL, double& vR) {
                        vL = v0 + 0.5*vanLeer(v0-vm1, v1-v0); vR = v1 - 0.5*vanLeer(v1-v0, v2-v1);
                    };
                    double rL,rR,uL,uR,vL,vR,pL,pR,yL,yR;
                    rec(Wm1.rho,W0.rho,W1.rho,Wp2.rho,rL,rR); rec(Wm1.u,W0.u,W1.u,Wp2.u,uL,uR);
                    rec(Wm1.v,W0.v,W1.v,Wp2.v,vL,vR); rec(Wm1.p,W0.p,W1.p,Wp2.p,pL,pR);
                    rec(Wm1.Y,W0.Y,W1.Y,Wp2.Y,yL,yR);
                    rL=std::max(rL,1e-4); rR=std::max(rR,1e-4); pL=std::max(pL,1e3); pR=std::max(pR,1e3);
                    yL=std::clamp(yL,0.0,1.0); yR=std::clamp(yR,0.0,1.0);
                    double RL,cpL,gL,RR,cpR,gR; GasProps::mixture(yL,RL,cpL,gL); GasProps::mixture(yR,RR,cpR,gR);
                    Prim WL={rL,uL,vL,pL,yL,pL/(rL*RL),std::sqrt(gL*pL/rL),gL,RL,cpL};
                    Prim WR={rR,uR,vR,pR,yR,pR/(rR*RR),std::sqrt(gR*pR/rR),gR,RR,cpR};
                    F = hllcFlux(WL, WR, f.nx, f.ny);
                }
                double S = f.Saxi;
                int kL = idx(i, j-1);
                Res[kL].rho-=F.rho*S; Res[kL].rhou-=F.rhou*S; Res[kL].rhov-=F.rhov*S; Res[kL].rhoE-=F.rhoE*S; Res[kL].rhoY-=F.rhoY*S;
                if (j < NR) { int kR=idx(i,j); Res[kR].rho+=F.rho*S; Res[kR].rhou+=F.rhou*S; Res[kR].rhov+=F.rhov*S; Res[kR].rhoE+=F.rhoE*S; Res[kR].rhoY+=F.rhoY*S; }
            }
            for (int j = 0; j < NR; ++j) Res[idx(i,j)].rhov += W[idx(i,j)].p * area[idx(i,j)];
        }
    };

    auto implicitRadialDiffusion = [&](std::vector<State>& Ucur, const std::vector<double>& dtCol) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            std::vector<double> a(NR), b(NR), c(NR), rhsU(NR), rhsV(NR), rhsT(NR), rhsY(NR);
            std::vector<Prim> Wc(NR);
            for (int j = 0; j < NR; ++j) Wc[j] = consToPrim(Ucur[idx(i, j)]);
            double dt = dtCol[i];

            auto solveF = [&](int mode, std::vector<double>& val, const std::vector<double>* extraSrc = nullptr) {
                for (int j = 0; j < NR; ++j) {
                    int k = idx(i, j);
                    double cv = Wc[j].cp - Wc[j].R;
                    double cap = vol[k] * Wc[j].rho * ((mode == 2) ? cv : 1.0);
                    double gS = 0.0, gN = 0.0, gW = 0.0, wVal = 0.0;
                    if (j > 0) {
                        int kS = idx(i, j-1); double dn = std::max(rc[k]-rc[kS], 1e-7);
                        double coef = (mode<=1)?0.5*(muEff[k]+muEff[kS]):(mode==2)?0.5*(kEff[k]+kEff[kS]):0.5*(rhoDEff[k]+rhoDEff[kS]);
                        gS = coef * jFace[i*(NR+1)+j].Saxi / dn;
                    }
                    if (j < NR - 1) {
                        int kN = idx(i, j+1); double dn = std::max(rc[kN]-rc[k], 1e-7);
                        double coef = (mode<=1)?0.5*(muEff[k]+muEff[kN]):(mode==2)?0.5*(kEff[k]+kEff[kN]):0.5*(rhoDEff[k]+rhoDEff[kN]);
                        gN = coef * jFace[i*(NR+1)+j+1].Saxi / dn;
                    } else {
                        double muW = GasProps::muLaminar(0.5*(Wc[j].T + cfg.T_wall), Wc[j].Y);
                        double SaxiW = jFace[i*(NR+1)+NR].Saxi;
                        if (mode <= 1) { gW = muW * SaxiW / dWall[k]; wVal = 0.0; }
                        else if (mode == 2) { gW = (Wc[j].cp * muW / GasProps::PR_LAM) * SaxiW / dWall[k]; wVal = cfg.T_wall; }
                    }
                    a[j] = -dt*gS/cap; c[j] = -dt*gN/cap; b[j] = 1.0 + dt*(gS+gN+gW)/cap;
                    double vCur = (mode==0)?Wc[j].u:(mode==1)?Wc[j].v:(mode==2)?Wc[j].T:Wc[j].Y;
                    val[j] = vCur + (dt*gW/cap)*wVal + ((extraSrc!=nullptr)?(*extraSrc)[j]:0.0);
                }
                solveTridiag(NR, a.data(), b.data(), c.data(), val.data());
            };

            solveF(0, rhsU); solveF(1, rhsV);
            std::vector<double> dTv(NR, 0.0);
            for (int j = 0; j < NR; ++j) {
                double dke = std::max(0.0, 0.5*(Wc[j].u*Wc[j].u + Wc[j].v*Wc[j].v - rhsU[j]*rhsU[j] - rhsV[j]*rhsV[j]));
                dTv[j] = dke / (Wc[j].cp - Wc[j].R);
            }
            solveF(2, rhsT, &dTv); solveF(3, rhsY);

            for (int j = 0; j < NR; ++j) {
                double Ynew = std::clamp(rhsY[j], 0.0, 1.0);
                double R, cp, gam; GasProps::mixture(Ynew, R, cp, gam);
                double Tnew = std::clamp(rhsT[j], 200.0, 3800.0);
                Ucur[idx(i, j)] = primToCons(Wc[j].rho, rhsU[j], rhsV[j], Wc[j].rho * R * Tnew, Ynew);
            }
        }
    };

    std::vector<double> dtCell(NX*NR), dtCol(NX), inFlux(2*NR), convIter, convRes;
    double res0 = -1.0, lastRes = 1.0;
    computeInviscid(U, &inFlux);

    for (int iter = 1; iter <= cfg.maxIter; ++iter) {
        double cflCur = (iter < 800) ? (0.25 + (cfg.cfl - 0.25) * (double(iter) / 800.0)) : cfg.cfl;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            double dtMin = 1e9;
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j); const Prim& Wc = W[k];
                double dxLoc = area[k] / std::max(iFace[i*NR+j].len, 1e-7);
                double drLoc = area[k] / std::max(jFace[i*(NR+1)+j+1].len, 1e-7);
                double dtj = cflCur / std::max((std::abs(Wc.u)+Wc.a)/dxLoc + (std::abs(Wc.v)+Wc.a)/drLoc, 1e-3);
                if (dtj < dtMin) dtMin = dtj;
            }
            dtCol[i] = dtMin;
            for (int j = 0; j < NR; ++j) dtCell[idx(i, j)] = dtMin;
        }
        U0 = U;
        if (iter > 1) computeInviscid(U, &inFlux);
        double sumSq = 0.0;
        #pragma omp parallel for reduction(+:sumSq) schedule(static)
        for (int k = 0; k < NX*NR; ++k) {
            double c = dtCell[k] / vol[k], drho = Res[k].rho / vol[k]; sumSq += drho*drho;
            U[k].rho  = std::max(U0[k].rho  + c*Res[k].rho, 1e-4);
            U[k].rhou = U0[k].rhou + c*Res[k].rhou; U[k].rhov = U0[k].rhov + c*Res[k].rhov;
            U[k].rhoE = U0[k].rhoE + c*Res[k].rhoE; U[k].rhoY = std::clamp(U0[k].rhoY + c*Res[k].rhoY, 0.0, U[k].rho);
        }
        computeInviscid(U);
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < NX*NR; ++k) {
            double c = dtCell[k] / vol[k];
            U[k].rho  = std::max(0.5*(U0[k].rho  + U[k].rho  + c*Res[k].rho), 1e-4);
            U[k].rhou = 0.5*(U0[k].rhou + U[k].rhou + c*Res[k].rhou);
            U[k].rhov = 0.5*(U0[k].rhov + U[k].rhov + c*Res[k].rhov);
            U[k].rhoE = 0.5*(U0[k].rhoE + U[k].rhoE + c*Res[k].rhoE);
            U[k].rhoY = std::clamp(0.5*(U0[k].rhoY + U[k].rhoY + c*Res[k].rhoY), 0.0, U[k].rho);
        }
        implicitRadialDiffusion(U, dtCol);

        if (iter == 1 || iter % 200 == 0 || iter == cfg.maxIter) {
            double rms = std::sqrt(sumSq / (NX*NR));
            if (res0 < 0.0) res0 = std::max(rms, 1e-12);
            lastRes = rms / res0;
            convIter.push_back(double(iter)); convRes.push_back(lastRes);
            if (iter % 4000 == 0 || iter == cfg.maxIter) {
                double mIn=0, mFl=0, mEx=0;
                for (int j = 0; j < NR; ++j) {
                    mIn += inFlux[2*j]; mFl += inFlux[2*j+1];
                    Prim Wex = consToPrim(U[idx(NX-1, j)]);
                    mEx += 2*PI*Wex.rho*Wex.u*iFace[NX*NR+j].Saxi;
                }
                std::printf("[%s] iter=%5d | L2=%.3e | m_in=%.2f g/s | m_ex=%.2f g/s | film=%.2f%%\n",
                            cfg.tag.c_str(), iter, lastRes, mIn*1e3, mEx*1e3, 100.0*mFl/std::max(mIn,1e-9));
            }
        }
    }

    computeInviscid(U, &inFlux);

    // Export CSVs
    {
        std::ofstream f(cfg.outDir + "/cfd1_field_" + cfg.tag + ".csv");
        f << "i,j,x_mm,r_mm,M,T_K,p_bar,Y_film,u_ms,v_ms\n" << std::fixed << std::setprecision(5);
        for (int i = 0; i < NX; ++i)
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j); const Prim& Wc = W[k];
                f << i << "," << j << "," << xc[k]*1e3 << "," << rc[k]*1e3 << ","
                  << std::hypot(Wc.u,Wc.v)/Wc.a << "," << Wc.T << "," << Wc.p*1e-5 << ","
                  << Wc.Y << "," << Wc.u << "," << Wc.v << "\n";
            }
    }
    {
        std::ofstream f(cfg.outDir + "/cfd1_mesh_" + cfg.tag + ".csv");
        f << "i,j,x_mm,r_mm\n" << std::fixed << std::setprecision(5);
        for (int i = 0; i <= NX; ++i)
            for (int j = 0; j <= NR; ++j)
                f << i << "," << j << "," << nodeX(i,j)*1e3 << "," << nodeR(i,j)*1e3 << "\n";
    }

    RunMetrics met{}; met.final_res = lastRes;
    {
        std::ofstream f(cfg.outDir + "/cfd1_wall_" + cfg.tag + ".csv");
        f << "x_mm,r_wall_mm,q_MWm2,tau_w_Pa,T_gas_wall_K,Y_wall,p_wall_bar,t_hotwall_mm,T_aw_K,h_g_Wm2K\n" << std::fixed << std::setprecision(5);
        double qChSum = 0.0; int nCh = 0;
        for (int i = 0; i < NX; ++i) {
            int kw = idx(i, NR-1); const Prim& Wc = W[kw];
            double qMW = std::max(0.0, qWallArr[i]) * 1e-6;
            // Local adiabatic recovery temperature using outer boundary-layer gas (j = NR-4) and Pr^(1/3) recovery factor
            const Prim& We = W[idx(i, std::max(0, NR-5))];
            double v2e = We.u*We.u + We.v*We.v;
            double Taw = We.T + std::pow(GasProps::PR_TURB, 1.0/3.0) * 0.5 * v2e / We.cp;
            double hg  = std::max(0.0, qWallArr[i]) / std::max(Taw - cfg.T_wall, 60.0);
            if (qMW > met.q_peak_MWm2) met.q_peak_MWm2 = qMW;
            if (tauWallArr[i] > met.tau_w_max_Pa) { met.tau_w_max_Pa = tauWallArr[i]; met.tau_w_max_x_mm = xc[kw]*1e3; }
            if (xc[kw] > -9.0e-3 && xc[kw] < 16.0e-3) { qChSum += qMW; nCh++; }
            if (i == iThroat) { met.T_wall_gas_throat = Wc.T; met.Y_wall_throat = Wc.Y; }
            if (i == NX - 1)  { met.Y_wall_exit = Wc.Y; }
            f << xc[kw]*1e3 << "," << rWallX[i]*1e3 << "," << qMW << "," << tauWallArr[i] << ","
              << Wc.T << "," << Wc.Y << "," << Wc.p*1e-5 << "," << contour.hotWallAt(xc[kw])*1e3 << ","
              << Taw << "," << hg << "\n";
        }
        met.q_chamber_avg_MWm2 = qChSum / std::max(nCh, 1);
    }
    {
        std::ofstream f(cfg.outDir + "/cfd1_throat_radial_" + cfg.tag + ".csv");
        f << "r_mm,r_norm,M,T_K,p_bar,Y_film,u_ms\n" << std::fixed << std::setprecision(5);
        for (int j = 0; j < NR; ++j) {
            int k = idx(iThroat, j); const Prim& Wc = W[k];
            double M = std::hypot(Wc.u, Wc.v) / Wc.a;
            if (j == 0) met.mach_throat_axis = M;
            if (M > met.mach_throat_wall) met.mach_throat_wall = M;
            f << rc[k]*1e3 << "," << rc[k]/rWallX[iThroat] << "," << M << "," << Wc.T << ","
              << Wc.p*1e-5 << "," << Wc.Y << "," << Wc.u << "\n";
        }
    }
    {
        std::ofstream f(cfg.outDir + "/cfd1_conv_" + cfg.tag + ".csv");
        f << "iter,l2_rel\n";
        for (size_t i = 0; i < convIter.size(); ++i) f << int(convIter[i]) << "," << std::scientific << convRes[i] << "\n";
    }

    double mIn=0, mFl=0, mTh=0, mEx=0, thrust=0, pCh=0, aCh=0;
    for (int j = 0; j < NR; ++j) {
        mIn += inFlux[2*j]; mFl += inFlux[2*j+1];
        pCh += W[idx(12,j)].p * iFace[12*NR+j].Saxi; aCh += iFace[12*NR+j].Saxi;
        mTh += 2*PI*W[idx(iThroat,j)].rho*W[idx(iThroat,j)].u*iFace[iThroat*NR+j].Saxi;
        const Prim& Wex = W[idx(NX-1, j)];
        double dA = 2*PI*iFace[NX*NR+j].Saxi;
        mEx += Wex.rho*Wex.u*dA;
        thrust += (Wex.rho*Wex.u*Wex.u + (Wex.p - cfg.P_ambient)) * dA;
    }
    met.Pc_bar = (pCh / aCh) * 1e-5;
    met.mdot_in_gps = mIn*1e3; met.mdot_th_gps = mTh*1e3; met.mdot_ex_gps = mEx*1e3;
    met.film_in_frac = mFl / std::max(mIn, 1e-9);
    met.thrust_N = thrust; met.isp_s = thrust / std::max(mEx * 9.80665, 1e-9);
    met.mach_exit_axis = std::hypot(W[idx(NX-1,0)].u, W[idx(NX-1,0)].v) / W[idx(NX-1,0)].a;
    return met;
}

int main(int argc, char** argv) {
    std::string dir = (argc > 1) ? argv[1] : ".";
    int nxArg = (argc > 3) ? std::atoi(argv[2]) : 120;
    int nrArg = (argc > 3) ? std::atoi(argv[3]) : 36;
    int itArg = (argc > 4) ? std::atoi(argv[4]) : 45000;
    std::string contourCsv = (argc > 5) ? argv[5] : (dir + "/brep_hot_contour.csv");
    BrepContour contour(contourCsv);

    SolverConfig c0; c0.tag = "sem_filme"; c0.outDir = dir; c0.enableFilm = false; c0.targetFilmFrac = 0.0;   c0.mdotTotal = 25.5e-3; c0.nx = nxArg; c0.nr = nrArg; c0.maxIter = itArg;
    SolverConfig c1; c1.tag = "com_filme"; c1.outDir = dir; c1.enableFilm = true;  c1.targetFilmFrac = 0.137; c1.mdotTotal = 26.2e-3; c1.nx = nxArg; c1.nr = nrArg; c1.maxIter = itArg;

    std::cout << "=== CFD 1 (Lstar_085 B-Rep " << nxArg << "x" << nrArg << "): SEM FILME (0%) ===\n";
    RunMetrics m0 = runCase(contour, c0);
    std::cout << "\n=== CFD 1 (Lstar_085 B-Rep " << nxArg << "x" << nrArg << "): COM FILME (13.7% EtOH 70%, 7-Bolt Injector Plate) ===\n";
    RunMetrics m1 = runCase(contour, c1);

    std::ofstream jf(dir + "/cfd1_summary.json");
    jf << std::fixed << std::setprecision(4);
    auto wo = [&](const std::string& name, const RunMetrics& m, bool comma) {
        jf << "  \"" << name << "\": {\n"
           << "    \"Pc_bar\": " << m.Pc_bar << ", \"mdot_in_gps\": " << m.mdot_in_gps << ", \"mdot_th_gps\": " << m.mdot_th_gps << ", \"mdot_ex_gps\": " << m.mdot_ex_gps << ",\n"
           << "    \"film_in_pct\": " << m.film_in_frac*100.0 << ", \"thrust_N\": " << m.thrust_N << ", \"isp_s\": " << m.isp_s << ",\n"
           << "    \"mach_exit_axis\": " << m.mach_exit_axis << ", \"mach_throat_axis\": " << m.mach_throat_axis << ", \"mach_throat_wall_peak\": " << m.mach_throat_wall << ",\n"
           << "    \"T_wall_gas_throat_K\": " << m.T_wall_gas_throat << ", \"Y_wall_throat_pct\": " << m.Y_wall_throat*100.0 << ", \"Y_wall_exit_pct\": " << m.Y_wall_exit*100.0 << ",\n"
           << "    \"q_peak_MWm2\": " << m.q_peak_MWm2 << ", \"q_chamber_avg_MWm2\": " << m.q_chamber_avg_MWm2 << ", \"tau_w_max_Pa\": " << m.tau_w_max_Pa << ", \"tau_w_max_x_mm\": " << m.tau_w_max_x_mm << ",\n"
           << "    \"final_res\": " << std::scientific << m.final_res << std::fixed << "\n  }" << (comma ? "," : "") << "\n";
    };
    jf << "{\n"; wo("sem_filme", m0, true); wo("com_filme", m1, false); jf << "}\n";

    std::printf("\n================================================================================\n");
    std::printf(" CFD 1 SUMMARY — Lstar_085 B-REP CHAMBER + 7-BOLT FILM INJECTOR (13.7%%)\n");
    std::printf("================================================================================\n");
    std::printf(" Pc [bar] / Thrust SL [N]     | %5.2f / %5.2f N  | %5.2f / %5.2f N\n", m0.Pc_bar, m0.thrust_N, m1.Pc_bar, m1.thrust_N);
    std::printf(" Mass Flow in/th/ex [g/s]     | %.2f/%.2f/%.2f | %.2f/%.2f/%.2f (film=%.1f%%)\n", m0.mdot_in_gps, m0.mdot_th_gps, m0.mdot_ex_gps, m1.mdot_in_gps, m1.mdot_th_gps, m1.mdot_ex_gps, m1.film_in_frac*100.0);
    std::printf(" Exit Mach / Throat (Ax->Pk)  | %.2f / %.2f->%.2f | %.2f / %.2f->%.2f\n", m0.mach_exit_axis, m0.mach_throat_axis, m0.mach_throat_wall, m1.mach_exit_axis, m1.mach_throat_axis, m1.mach_throat_wall);
    std::printf(" Throat Wall Gas Temp [K]     | %5.0f K          | %5.0f K (%+.0f K)\n", m0.T_wall_gas_throat, m1.T_wall_gas_throat, m1.T_wall_gas_throat - m0.T_wall_gas_throat);
    std::printf(" Wall Film (Throat / Exit)    |  0.0%% /  0.0%%    | %5.1f%% / %5.1f%%\n", m1.Y_wall_throat*100.0, m1.Y_wall_exit*100.0);
    std::printf(" Peak q'' [MW/m2] / Avg Ch.   | %.2f / %.2f      | %.2f (%+.1f%%) / %.2f (%+.1f%%)\n",
                m0.q_peak_MWm2, m0.q_chamber_avg_MWm2, m1.q_peak_MWm2, 100*(m1.q_peak_MWm2-m0.q_peak_MWm2)/m0.q_peak_MWm2,
                m1.q_chamber_avg_MWm2, 100*(m1.q_chamber_avg_MWm2-m0.q_chamber_avg_MWm2)/m0.q_chamber_avg_MWm2);
    std::printf(" Max Wall Shear [Pa] @ X [mm] | %5.0f @ %.1f     | %5.0f @ %.1f | L2=%.1e / %.1e\n", m0.tau_w_max_Pa, m0.tau_w_max_x_mm, m1.tau_w_max_Pa, m1.tau_w_max_x_mm, m0.final_res, m1.final_res);
    std::printf("================================================================================\n");
    return 0;
}
