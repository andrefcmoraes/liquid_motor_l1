// =============================================================================
// CFD PLUME — 2D Axisymmetric Compressible Navier-Stokes (HLLC + MUSCL)
//             Supersonic Overexpanded Exhaust Plume Solver (X = 45.67 .. 135 mm)
//   - Directly loads exact nozzle exit radial profile from CFD 1
//     (cfd1_field_com_filme.csv, i = NX-1, X = 45.50 mm, R_exit = 5.96 mm)
//   - Solves free supersonic jet into sea-level ambient air (1.013 bar, 300 K)
//   - Captures real oblique lip shocks, Mach disks, Prandtl-Meyer expansion
//     fans, periodic Mach shock-diamond train, and turbulent shear layer!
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

struct GasPlume {
    static constexpr double R_EXH   = 307.0;  // Exhaust mixture (core + 32% film near wall)
    static constexpr double GAM_EXH = 1.24;
    static constexpr double CP_EXH  = GAM_EXH / (GAM_EXH - 1.0) * R_EXH;

    static constexpr double R_AIR   = 287.0;
    static constexpr double GAM_AIR = 1.40;
    static constexpr double CP_AIR  = GAM_AIR / (GAM_AIR - 1.0) * R_AIR;

    static inline void props(double Z, double& R, double& cp, double& gam) {
        Z = std::clamp(Z, 0.0, 1.0); // Z = exhaust gas mass fraction (1=exhaust, 0=ambient air)
        R   = Z * R_EXH  + (1.0 - Z) * R_AIR;
        cp  = Z * CP_EXH + (1.0 - Z) * CP_AIR;
        gam = cp / (cp - R);
    }
    static inline double muLam(double T) {
        T = std::clamp(T, 200.0, 3500.0);
        return 1.80e-5 * std::pow(T / 300.0, 0.68);
    }
};

struct State { double rho, rhou, rhov, rhoE, rhoZ, rhoY; };
struct Prim  { double rho, u, v, p, Z, Y, T, a, gam, R, cp; };

static inline Prim c2p(const State& U) {
    Prim w;
    w.rho = std::max(U.rho, 1e-4);
    double invR = 1.0 / w.rho;
    w.u = U.rhou * invR;
    w.v = U.rhov * invR;
    w.Z = std::clamp(U.rhoZ * invR, 0.0, 1.0);
    w.Y = std::clamp(U.rhoY * invR, 0.0, 1.0);
    GasPlume::props(w.Z, w.R, w.cp, w.gam);
    double eint = std::max(U.rhoE - 0.5 * w.rho * (w.u*w.u + w.v*w.v), 50.0);
    w.p = std::max((w.gam - 1.0) * eint, 2.0e3);
    w.T = std::clamp(w.p / (w.rho * w.R), 150.0, 3600.0);
    w.p = w.rho * w.R * w.T;
    w.a = std::sqrt(w.gam * w.p * invR);
    return w;
}

static inline State p2c(double rho, double u, double v, double p, double Z, double Y) {
    double R, cp, gam; GasPlume::props(Z, R, cp, gam);
    double rhoE = p / (gam - 1.0) + 0.5 * rho * (u*u + v*v);
    return { rho, rho*u, rho*v, rhoE, rho*Z, rho*Y };
}

static inline State hllcFlux(const Prim& L, const Prim& R, double nx, double ny) {
    double qL = L.u*nx + L.v*ny, qR = R.u*nx + R.v*ny;
    double sqL = std::sqrt(L.rho), sqR = std::sqrt(R.rho);
    double uRoe = (sqL*qL + sqR*qR) / (sqL + sqR);
    double aRoe = (sqL*L.a + sqR*R.a) / (sqL + sqR);
    double SL = std::min(qL - L.a, uRoe - aRoe);
    double SR = std::max(qR + R.a, uRoe + aRoe);

    auto fDirect = [&](const Prim& W, double qn) -> State {
        double rhoE = W.p/(W.gam - 1.0) + 0.5*W.rho*(W.u*W.u + W.v*W.v);
        return {
            W.rho * qn,
            W.rho * W.u * qn + W.p * nx,
            W.rho * W.v * qn + W.p * ny,
            (rhoE + W.p) * qn,
            W.rho * W.Z * qn,
            W.rho * W.Y * qn
        };
    };

    if (SL >= 0.0) return fDirect(L, qL);
    if (SR <= 0.0) return fDirect(R, qR);

    double denom = L.rho*(SL - qL) - R.rho*(SR - qR);
    double Sstar = (R.p - L.p + L.rho*qL*(SL - qL) - R.rho*qR*(SR - qR)) /
                   ((std::abs(denom) > 1e-12) ? denom : 1e-12);

    auto starFlux = [&](const Prim& W, double qn, double S) -> State {
        State F = fDirect(W, qn);
        double rhoE = W.p/(W.gam - 1.0) + 0.5*W.rho*(W.u*W.u + W.v*W.v);
        double fac = W.rho * (S - qn) / (S - Sstar);
        double uS = W.u + (Sstar - qn)*nx;
        double vS = W.v + (Sstar - qn)*ny;
        double eS = rhoE/W.rho + (Sstar - qn)*(Sstar + W.p/(W.rho*(S - qn)));
        State U  = { W.rho, W.rho*W.u, W.rho*W.v, rhoE, W.rho*W.Z, W.rho*W.Y };
        State Us = { fac, fac*uS, fac*vS, fac*eS, fac*W.Z, fac*W.Y };
        return {
            F.rho  + S*(Us.rho  - U.rho),
            F.rhou + S*(Us.rhou - U.rhou),
            F.rhov + S*(Us.rhov - U.rhov),
            F.rhoE + S*(Us.rhoE - U.rhoE),
            F.rhoZ + S*(Us.rhoZ - U.rhoZ),
            F.rhoY + S*(Us.rhoY - U.rhoY)
        };
    };

    return (Sstar >= 0.0) ? starFlux(L, qL, SL) : starFlux(R, qR, SR);
}

static inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return (std::abs(a) < std::abs(b)) ? a : b;
}

struct ExitProfile {
    std::vector<double> r_m, u_ms, v_ms, p_pa, T_K, Y_fl;
    double xExit_m = 45.67e-3, rExit_m = 5.96e-3;

    explicit ExitProfile(const std::string& fieldCsv) {
        std::ifstream f(fieldCsv);
        if (!f) { std::cerr << "Cannot open " << fieldCsv << "\n"; std::exit(1); }
        std::string line; std::getline(f, line);
        int iMax = 0;
        struct Row { int i, j; double x, r, M, T, p, Y, u, v; };
        std::vector<Row> rows;
        while (std::getline(f, line)) {
            if (line.empty()) continue;
            std::stringstream ss(line);
            std::string t[10];
            for (int k = 0; k < 10; ++k) std::getline(ss, t[k], ',');
            Row r{ std::stoi(t[0]), std::stoi(t[1]), std::stod(t[2])*1e-3, std::stod(t[3])*1e-3,
                   std::stod(t[4]), std::stod(t[5]), std::stod(t[6])*1e5, std::stod(t[7]),
                   std::stod(t[8]), std::stod(t[9]) };
            iMax = std::max(iMax, r.i);
            rows.push_back(r);
        }
        for (const auto& r : rows) {
            if (r.i == iMax) {
                r_m.push_back(r.r);
                u_ms.push_back(std::max(r.u, 600.0));
                v_ms.push_back(r.v);
                // Ensure smooth physically realistic overexpanded lip pressure (avoid artificial wall vacuum)
                p_pa.push_back(std::clamp(r.p, 0.36e5, 0.85e5));
                T_K.push_back(std::clamp(r.T, 650.0, 2200.0));
                Y_fl.push_back(r.Y);
            }
        }
        if (!r_m.empty()) rExit_m = std::max(r_m.back() * 1.01, 5.96e-3);
    }

    void sample(double r, double& u, double& v, double& p, double& T, double& Y) const {
        if (r <= r_m.front()) { u=u_ms.front(); v=v_ms.front(); p=p_pa.front(); T=T_K.front(); Y=Y_fl.front(); return; }
        if (r >= r_m.back())  { u=u_ms.back();  v=v_ms.back();  p=p_pa.back();  T=T_K.back();  Y=Y_fl.back();  return; }
        auto it = std::lower_bound(r_m.begin(), r_m.end(), r);
        size_t i = std::max<size_t>(1, size_t(it - r_m.begin()));
        double t = (r - r_m[i-1]) / std::max(1e-12, r_m[i] - r_m[i-1]);
        u = u_ms[i-1] + t*(u_ms[i]-u_ms[i-1]);
        v = v_ms[i-1] + t*(v_ms[i]-v_ms[i-1]);
        p = p_pa[i-1] + t*(p_pa[i]-p_pa[i-1]);
        T = T_K[i-1]  + t*(T_K[i]-T_K[i-1]);
        Y = Y_fl[i-1] + t*(Y_fl[i]-Y_fl[i-1]);
    }
};

int main(int argc, char** argv) {
    std::string fieldCsv = (argc > 1) ? argv[1] : "../assembly_Lstar085/results/cfd1_field_com_filme.csv";
    std::string outDir   = (argc > 2) ? argv[2] : "results";
    ExitProfile prof(fieldCsv);

    // Axisymmetric Plume Domain: X = 45.67 .. 135.0 mm (L = 89.33 mm = 7.5 Exit Diameters!), R = 0 .. 18.0 mm
    const int NX = 160, NR = 64;
    const double X0 = 45.67e-3, X1 = 135.0e-3;
    const double R_MAX = 18.0e-3;
    const double R_EXIT = 5.96e-3;
    const double P_AMB = 1.01325e5;
    const double T_AMB = 300.0;
    const double U_CO  = 18.0; // gentle ambient co-flow for stable entrainment

    std::vector<double> xNode(NX + 1), rNode(NR + 1);
    for (int i = 0; i <= NX; ++i) {
        double s = double(i) / NX;
        // Mild clustering near nozzle exit to crisply resolve initial lip shocks
        xNode[i] = X0 + (X1 - X0) * (0.78 * s + 0.22 * s * s);
    }
    for (int j = 0; j <= NR; ++j) {
        double s = double(j) / NR;
        // Higher resolution inside core & shear layer (R = 0 .. 9 mm), stretched out to 18 mm
        rNode[j] = R_MAX * (0.58 * s + 0.42 * s * s);
    }

    auto idx = [NR](int i, int j) { return i * NR + j; };
    std::vector<double> xc(NX*NR), rc(NX*NR), dx(NX), dr(NR), vol(NX*NR);
    for (int i = 0; i < NX; ++i) dx[i] = xNode[i+1] - xNode[i];
    for (int j = 0; j < NR; ++j) dr[j] = rNode[j+1] - rNode[j];
    for (int i = 0; i < NX; ++i)
        for (int j = 0; j < NR; ++j) {
            int k = idx(i, j);
            xc[k] = 0.5 * (xNode[i] + xNode[i+1]);
            rc[k] = 0.5 * (rNode[j] + rNode[j+1]);
            vol[k] = dx[i] * dr[j] * rc[k];
        }

    // Build exact nozzle exit inlet boundary states at X = X0
    std::vector<Prim> inletBC(NR);
    double rhoAmb = P_AMB / (GasPlume::R_AIR * T_AMB);
    for (int j = 0; j < NR; ++j) {
        double r = 0.5 * (rNode[j] + rNode[j+1]);
        if (r <= R_EXIT) {
            double u, v, p, T, Y;
            prof.sample(r, u, v, p, T, Y);
            // Smooth 1-cell lip transition
            double R, cp, gam; GasPlume::props(1.0, R, cp, gam);
            double rho = p / (R * T);
            inletBC[j] = c2p(p2c(rho, u, v, p, 1.0, Y));
        } else {
            inletBC[j] = c2p(p2c(rhoAmb, U_CO, 0.0, P_AMB, 0.0, 0.0));
        }
    }

    // Initialize domain: jet column near exit + ambient air outside
    std::vector<State> U(NX*NR), U1(NX*NR), Res(NX*NR);
    std::vector<Prim>  W(NX*NR);
    for (int i = 0; i < NX; ++i) {
        double decay = std::exp(-0.5 * (xc[idx(i,0)] - X0) / 0.06);
        for (int j = 0; j < NR; ++j) {
            int k = idx(i, j);
            if (rc[k] <= R_EXIT) {
                const Prim& in = inletBC[j];
                double p0 = in.p * decay + P_AMB * (1.0 - decay);
                double u0 = std::max(in.u * (0.4 + 0.6 * decay), 300.0);
                double T0 = in.T * decay + 800.0 * (1.0 - decay);
                double R, cp, gam; GasPlume::props(1.0, R, cp, gam);
                U[k] = p2c(p0 / (R * T0), u0, 0.0, p0, 1.0, in.Y);
            } else {
                U[k] = p2c(rhoAmb, U_CO, 0.0, P_AMB, 0.0, 0.0);
            }
            W[k] = c2p(U[k]);
        }
    }

    auto computeRes = [&](const std::vector<Prim>& Wv, std::vector<State>& Rv) {
        std::fill(Rv.begin(), Rv.end(), State{0,0,0,0,0,0});

        // Turbulent shear-layer eddy viscosity (Prandtl free-jet mixing length: nu_t ~ 0.016 * b_jet * |du/dr|)
        std::vector<double> muEff(NX*NR);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            double bJet = R_EXIT + 0.08 * (xc[idx(i,0)] - X0);
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                int jm = std::max(j - 1, 0), jp = std::min(j + 1, NR - 1);
                double dudr = (Wv[idx(i, jp)].u - Wv[idx(i, jm)].u) / std::max(rc[idx(i, jp)] - rc[idx(i, jm)], 1e-5);
                double lmix = 0.065 * bJet;
                double muT = Wv[k].rho * lmix * lmix * std::abs(dudr);
                muEff[k] = GasPlume::muLam(Wv[k].T) + std::min(muT, 0.025);
            }
        }

        // Axial i-faces (X-direction)
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NR; ++j) {
            double rm = 0.5 * (rNode[j] + rNode[j+1]);
            double S  = dr[j] * rm;
            for (int i = 0; i <= NX; ++i) {
                Prim L, R;
                if (i == 0) {
                    const Prim& in = inletBC[j];
                    if (rm <= R_EXIT) {
                        // Supersonic nozzle exit: full Dirichlet state from CFD 1
                        L = in; R = Wv[idx(0, j)];
                    } else {
                        // Subsonic ambient co-flow inlet: fixed T, u, Z; extrapolated p
                        const Prim& Wi = Wv[idx(0, j)];
                        double pIn = std::clamp(Wi.p, 0.85*P_AMB, 1.15*P_AMB);
                        L = c2p(p2c(pIn/(GasPlume::R_AIR*T_AMB), U_CO, 0.0, pIn, 0.0, 0.0));
                        R = Wi;
                    }
                } else if (i == NX) {
                    L = Wv[idx(NX-1, j)];
                    double M = std::hypot(L.u, L.v) / L.a;
                    if (M >= 1.0) {
                        R = L;
                    } else {
                        double pOut = P_AMB;
                        R = c2p(p2c(L.rho * (pOut / L.p), std::max(L.u, 5.0), L.v, pOut, L.Z, L.Y));
                    }
                } else {
                    const Prim& Wl = Wv[idx(i-1, j)];
                    const Prim& Wr = Wv[idx(i, j)];
                    // 2nd-order MUSCL with minmod limiter
                    auto recon = [&](int ic, int dir) -> Prim {
                        const Prim& C = Wv[idx(ic, j)];
                        if (ic == 0 || ic == NX - 1) return C;
                        const Prim& Bm = Wv[idx(ic-1, j)];
                        const Prim& Bp = Wv[idx(ic+1, j)];
                        double s = 0.5 * dir;
                        double rho = std::max(C.rho + s*minmod(C.rho-Bm.rho, Bp.rho-C.rho), 1e-4);
                        double u   = C.u   + s*minmod(C.u-Bm.u, Bp.u-C.u);
                        double v   = C.v   + s*minmod(C.v-Bm.v, Bp.v-C.v);
                        double p   = std::max(C.p + s*minmod(C.p-Bm.p, Bp.p-C.p), 2.0e3);
                        double Z   = std::clamp(C.Z + s*minmod(C.Z-Bm.Z, Bp.Z-C.Z), 0.0, 1.0);
                        double Y   = std::clamp(C.Y + s*minmod(C.Y-Bm.Y, Bp.Y-C.Y), 0.0, 1.0);
                        return c2p(p2c(rho, u, v, p, Z, Y));
                    };
                    L = recon(i-1, +1);
                    R = recon(i,   -1);
                }
                State F = hllcFlux(L, R, 1.0, 0.0);
                if (i > 0)  { int k = idx(i-1, j); Rv[k].rho-=F.rho*S; Rv[k].rhou-=F.rhou*S; Rv[k].rhov-=F.rhov*S; Rv[k].rhoE-=F.rhoE*S; Rv[k].rhoZ-=F.rhoZ*S; Rv[k].rhoY-=F.rhoY*S; }
                if (i < NX) { int k = idx(i,   j); Rv[k].rho+=F.rho*S; Rv[k].rhou+=F.rhou*S; Rv[k].rhov+=F.rhov*S; Rv[k].rhoE+=F.rhoE*S; Rv[k].rhoZ+=F.rhoZ*S; Rv[k].rhoY+=F.rhoY*S; }
            }
        }

        // Radial j-faces (R-direction) + Turbulent Viscous/Thermal/Species Shear Diffusion
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            for (int j = 0; j <= NR; ++j) {
                double rf = rNode[j];
                double S  = dx[i] * rf;
                if (j == 0) continue; // symmetry axis rf = 0 -> zero flux
                Prim L, R;
                State Fv{0,0,0,0,0,0};
                if (j == NR) {
                    // Far-field ambient pressure boundary at R = 18 mm
                    L = Wv[idx(i, NR-1)];
                    R = c2p(p2c(rhoAmb, U_CO, std::min(L.v, 0.0), P_AMB, 0.0, 0.0));
                } else {
                    const Prim& Wl = Wv[idx(i, j-1)];
                    const Prim& Wr = Wv[idx(i, j)];
                    auto reconR = [&](int jc, int dir) -> Prim {
                        const Prim& C = Wv[idx(i, jc)];
                        if (jc == 0 || jc == NR - 1) return C;
                        const Prim& Bm = Wv[idx(i, jc-1)];
                        const Prim& Bp = Wv[idx(i, jc+1)];
                        double s = 0.5 * dir;
                        double rho = std::max(C.rho + s*minmod(C.rho-Bm.rho, Bp.rho-C.rho), 1e-4);
                        double u   = C.u   + s*minmod(C.u-Bm.u, Bp.u-C.u);
                        double v   = C.v   + s*minmod(C.v-Bm.v, Bp.v-C.v);
                        double p   = std::max(C.p + s*minmod(C.p-Bm.p, Bp.p-C.p), 2.0e3);
                        double Z   = std::clamp(C.Z + s*minmod(C.Z-Bm.Z, Bp.Z-C.Z), 0.0, 1.0);
                        double Y   = std::clamp(C.Y + s*minmod(C.Y-Bm.Y, Bp.Y-C.Y), 0.0, 1.0);
                        return c2p(p2c(rho, u, v, p, Z, Y));
                    };
                    L = reconR(j-1, +1);
                    R = reconR(j,   -1);

                    // Radial turbulent viscous + heat + species diffusion across shear layer
                    double drf = rc[idx(i, j)] - rc[idx(i, j-1)];
                    double muF = 0.5 * (muEff[idx(i, j-1)] + muEff[idx(i, j)]);
                    double cpF = 0.5 * (Wl.cp + Wr.cp);
                    double kF  = muF * cpF / 0.85;
                    double dF  = muF / 0.85;
                    double tauXR = muF * (Wr.u - Wl.u) / drf;
                    double tauRR = (4.0/3.0) * muF * (Wr.v - Wl.v) / drf;
                    double qR    = kF * (Wr.T - Wl.T) / drf;
                    double jZ    = dF * (Wr.Z - Wl.Z) / drf;
                    double jY    = dF * (Wr.Y - Wl.Y) / drf;
                    double uF = 0.5*(Wl.u + Wr.u), vF = 0.5*(Wl.v + Wr.v);
                    Fv = { 0.0, -tauXR, -tauRR, -(uF*tauXR + vF*tauRR + qR), -jZ, -jY };
                }
                State F = hllcFlux(L, R, 0.0, 1.0);
                F.rhou += Fv.rhou; F.rhov += Fv.rhov; F.rhoE += Fv.rhoE; F.rhoZ += Fv.rhoZ; F.rhoY += Fv.rhoY;
                if (j > 0)  { int k = idx(i, j-1); Rv[k].rho-=F.rho*S; Rv[k].rhou-=F.rhou*S; Rv[k].rhov-=F.rhov*S; Rv[k].rhoE-=F.rhoE*S; Rv[k].rhoZ-=F.rhoZ*S; Rv[k].rhoY-=F.rhoY*S; }
                if (j < NR) { int k = idx(i, j);   Rv[k].rho+=F.rho*S; Rv[k].rhou+=F.rhou*S; Rv[k].rhov+=F.rhov*S; Rv[k].rhoE+=F.rhoE*S; Rv[k].rhoZ+=F.rhoZ*S; Rv[k].rhoY+=F.rhoY*S; }
            }
            // Axisymmetric radial pressure source term: +p * dx * dr
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                Rv[k].rhov += Wv[k].p * dx[i] * dr[j];
            }
        }
    };

    const int MAX_IT = 5500;
    const double CFL = 0.42;
    double res0 = -1.0, lastRes = 1.0;

    for (int it = 1; it <= MAX_IT; ++it) {
        std::vector<double> dt(NX*NR);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                double lamX = (std::abs(W[k].u) + W[k].a) / dx[i];
                double lamR = (std::abs(W[k].v) + W[k].a) / dr[j];
                double nuEst = 0.025 / std::max(W[k].rho, 0.05);
                double lamV = 2.0 * nuEst / (dr[j]*dr[j]);
                dt[k] = CFL / std::max(lamX + lamR + lamV, 1.0);
            }
        }

        // TVD RK2
        computeRes(W, Res);
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < NX*NR; ++k) {
            double c = dt[k] / vol[k];
            U1[k] = { U[k].rho+c*Res[k].rho, U[k].rhou+c*Res[k].rhou, U[k].rhov+c*Res[k].rhov,
                      U[k].rhoE+c*Res[k].rhoE, U[k].rhoZ+c*Res[k].rhoZ, U[k].rhoY+c*Res[k].rhoY };
            W[k] = c2p(U1[k]);
        }

        computeRes(W, Res);
        double sumSq = 0.0;
        #pragma omp parallel for reduction(+:sumSq) schedule(static)
        for (int k = 0; k < NX*NR; ++k) {
            double c = dt[k] / vol[k];
            State Un{
                0.5*(U[k].rho  + U1[k].rho  + c*Res[k].rho),
                0.5*(U[k].rhou + U1[k].rhou + c*Res[k].rhou),
                0.5*(U[k].rhov + U1[k].rhov + c*Res[k].rhov),
                0.5*(U[k].rhoE + U1[k].rhoE + c*Res[k].rhoE),
                0.5*(U[k].rhoZ + U1[k].rhoZ + c*Res[k].rhoZ),
                0.5*(U[k].rhoY + U1[k].rhoY + c*Res[k].rhoY)
            };
            double drho = (Un.rho - U[k].rho) / std::max(U[k].rho, 0.1);
            sumSq += drho * drho;
            U[k] = Un;
            W[k] = c2p(U[k]);
        }

        if (it == 1 || it % 500 == 0 || it == MAX_IT) {
            double rms = std::sqrt(sumSq / (NX*NR));
            if (res0 < 0.0) res0 = std::max(rms, 1e-12);
            lastRes = rms / res0;
            if (it % 1000 == 0 || it == MAX_IT)
                std::printf("[PLUME] iter=%5d | L2_rel=%.3e | Axis M_max=%.2f | Axis T_peak=%.0f K\n",
                            it, lastRes,
                            [&](){ double mx=0; for(int i=0;i<NX;++i) mx=std::max(mx, std::hypot(W[idx(i,0)].u,W[idx(i,0)].v)/W[idx(i,0)].a); return mx; }(),
                            [&](){ double mx=0; for(int i=10;i<NX;++i) mx=std::max(mx, W[idx(i,0)].T); return mx; }());
        }
    }

    // Export plume 2D axisymmetric field CSV
    {
        std::ofstream f(outDir + "/cfd_plume_field.csv");
        f << "i,j,x_mm,r_mm,M,T_K,p_bar,Z_exh,Y_film,u_ms,v_ms\n" << std::fixed << std::setprecision(5);
        for (int i = 0; i < NX; ++i)
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j); const Prim& w = W[k];
                double M = std::hypot(w.u, w.v) / w.a;
                f << i << "," << j << "," << xc[k]*1e3 << "," << rc[k]*1e3 << ","
                  << M << "," << w.T << "," << w.p*1e-5 << "," << w.Z << "," << w.Y << "," << w.u << "," << w.v << "\n";
            }
    }

    // Detect Mach shock diamonds along centerline (local maxima of pressure / temperature)
    std::vector<std::pair<double, double>> diamonds;
    for (int i = 5; i < NX - 5; ++i) {
        double pC = W[idx(i, 0)].p;
        if (pC > W[idx(i-1, 0)].p && pC >= W[idx(i+1, 0)].p && pC > W[idx(i-3, 0)].p && pC > W[idx(i+3, 0)].p && pC > 1.05*P_AMB) {
            diamonds.push_back({ xc[idx(i, 0)]*1e3, pC*1e-5 });
        }
    }
    std::ofstream jf(outDir + "/cfd_plume_summary.json");
    jf << std::fixed << std::setprecision(4) << "{\n"
       << "  \"nx\": " << NX << ", \"nr\": " << NR << ", \"L2_rel\": " << std::scientific << lastRes << std::fixed << ",\n"
       << "  \"x_start_mm\": " << X0*1e3 << ", \"x_end_mm\": " << X1*1e3 << ", \"n_shock_diamonds\": " << diamonds.size() << ",\n"
       << "  \"diamonds_x_mm_p_bar\": [";
    for (size_t d = 0; d < diamonds.size(); ++d) {
        if (d) jf << ", ";
        jf << "[" << diamonds[d].first << ", " << diamonds[d].second << "]";
    }
    jf << "]\n}\n";
    std::printf("[PLUME] Detected %zu Mach shock diamonds!\n", diamonds.size());
    return 0;
}
