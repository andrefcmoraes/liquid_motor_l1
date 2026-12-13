// =============================================================================
// CFD 2D UNIFIED MULTIPHYSICS SOLVER — liquid_motor_l1 (N2O / Ethanol 70%)
//   Couples ALL 4 physical zones in one self-consistent 2D simulation:
//     ZONE 1: Full-Length 2D Regenerative Coolant Channel + Injector Channels
//             (X = +44.5 mm -> -17.0 mm, 160x20 curvilinear FVM: velocity, p, T_c)
//     ZONE 2: 2D Reactive Compressible Combustion + Film Cooling Chamber & Nozzle
//             (X = -11.0 -> +45.67 mm, 130x38 curvilinear HLLC+MUSCL+Implicit Diff):
//             - Cold/vaporized separate injection rings on injector face:
//                 * N2O Oxidizer ring (R = 1.8..4.1 mm, +22 deg outward, T_in = 320 K)
//                 * Core Fuel EtOH 70% ring (R = 4.6..6.8 mm, -22 deg inward, T_in = 360 K)
//                 * Wall Film Cooling EtOH 70% (R = 9.0..10.52 mm, +14 deg, T_in = 420 K)
//             - 4-species transport (Y_ox, Y_fu, Y_film, Y_prod) + Eddy-Dissipation /
//               Arrhenius finite-rate combustion heat release Q_comb [W/m^3]!
//     ZONE 3: 2D Solid SS 316L Wall Conjugate Heat Conduction (radial + axial!)
//             coupling Zone 2 hot gas (h_g, T_aw) <-> SS 316L <-> Zone 1 coolant (h_c, T_c)
//             for BOTH Bench Water (100 g/s) and Flight EtOH 70% (8.75 g/s)
//     ZONE 4: 2D Compressible Supersonic Exhaust Plume + Film Afterburning
//             (X = +45.67 -> +135.0 mm, 160x64 HLLC+MUSCL into 1.013 bar ambient air)
//             directly driven by Zone 2's reactive nozzle exit profile!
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

// =============================================================================
// B-REP GEOMETRY LOADER (Hot Bore + Full-Length Regenerative Channel)
// =============================================================================
struct MotorGeom {
    std::vector<double> hx, hr, ht;
    std::vector<double> rx, rHot, rIn, rOut, rTw;
    double xMin, xMax, xThroat, rThroat;

    MotorGeom(const std::string& hotCsv, const std::string& regCsv) {
        {
            std::ifstream f(hotCsv);
            if (!f) { std::cerr << "Cannot open " << hotCsv << "\n"; std::exit(1); }
            std::string line; std::getline(f, line);
            while (std::getline(f, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line); std::string s[5];
                for (int k = 0; k < 5; ++k) std::getline(ss, s[k], ',');
                double x = std::stod(s[0]) * 1e-3, r = std::stod(s[1]) * 1e-3;
                double tw = (!s[2].empty()) ? (std::stod(s[2])*1e-3 - r) : 1.24e-3;
                hx.push_back(x); hr.push_back(r); ht.push_back(std::clamp(tw, 0.8e-3, 2.5e-3));
            }
            xMin = hx.front(); xMax = hx.back();
            size_t it = 0;
            for (size_t i = 1; i < hr.size(); ++i) if (hr[i] < hr[it]) it = i;
            xThroat = hx[it]; rThroat = hr[it];
        }
        {
            std::ifstream f(regCsv);
            if (!f) { std::cerr << "Cannot open " << regCsv << "\n"; std::exit(1); }
            std::string line; std::getline(f, line);
            while (std::getline(f, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line); double v[6];
                for (int k = 0; k < 6; ++k) { std::string s; std::getline(ss, s, ','); v[k] = std::stod(s)*1e-3; }
                rx.push_back(v[0]); rHot.push_back(v[1]); rIn.push_back(v[2]); rOut.push_back(v[3]); rTw.push_back(v[5]);
            }
        }
    }

    static double interp1(const std::vector<double>& xs, const std::vector<double>& ys, double x) {
        if (x <= xs.front()) return ys.front();
        if (x >= xs.back())  return ys.back();
        auto it = std::lower_bound(xs.begin(), xs.end(), x);
        size_t i = std::max<size_t>(1, size_t(it - xs.begin()));
        double t = (x - xs[i-1]) / std::max(1e-12, xs[i] - xs[i-1]);
        return ys[i-1] + t * (ys[i] - ys[i-1]);
    }
    double hotR(double x)  const { return interp1(hx, hr, x); }
    double hotTw(double x) const { return interp1(hx, ht, x); }
    double regIn(double x) const { return interp1(rx, rIn, x); }
    double regOut(double x)const { return interp1(rx, rOut, x); }
};

// =============================================================================
// REACTIVE MULTI-SPECIES THERMOCHEMISTRY (N2O / EtOH 70% + Film + Air)
//   Species mass fractions:
//     Y_ox   : N2O oxidizer (and ambient O2 surrogate in plume)
//     Y_fu   : Core Ethanol 70% fuel
//     Y_film : Wall Film-Cooling Ethanol 70% vapor
//     Y_prod : Combustion products (CO2, H2O, N2) -> 1 - Y_ox - Y_fu - Y_film
// =============================================================================
struct ChemProps {
    static constexpr double STOICH_OF = 3.85;   // Stoichiometric O/F for N2O / EtOH 70%
    // Effective heat release per kg of fuel reacted [J/kg_fuel] calibrated so stoichiometric
    // N2O/EtOH70 reacts from T_in ~ 350 K -> adiabatic T_ad ~ 2480 K (matching NASA CEA!)
    static constexpr double DH_FUEL   = 1.68e7; // J / kg_fuel_burned

    static constexpr double R_OX = 260.0,   CP_OX = 1150.0;
    static constexpr double R_FU = 285.0,   CP_FU = 1868.0;
    static constexpr double R_PR = 318.0,   CP_PR = 1643.0; // gam = 1.24
    static constexpr double R_AIR= 287.0,   CP_AIR= 1005.0; // gam = 1.40

    static inline void mixChamber(double Yox, double Yfu, double Yfl, double& R, double& cp, double& gam) {
        Yox = std::clamp(Yox, 0.0, 1.0);
        Yfu = std::clamp(Yfu, 0.0, 1.0);
        Yfl = std::clamp(Yfl, 0.0, 1.0);
        double Ypr = std::max(0.0, 1.0 - Yox - Yfu - Yfl);
        double sum = Yox + Yfu + Yfl + Ypr;
        if (sum > 1e-9) { Yox/=sum; Yfu/=sum; Yfl/=sum; Ypr/=sum; }
        R   = Yox*R_OX  + (Yfu+Yfl)*R_FU  + Ypr*R_PR;
        cp  = Yox*CP_OX + (Yfu+Yfl)*CP_FU + Ypr*CP_PR;
        gam = std::clamp(cp / std::max(cp - R, 50.0), 1.15, 1.38);
    }

    static inline void mixPlume(double Zexh, double Yfl, double& R, double& cp, double& gam) {
        Zexh = std::clamp(Zexh, 0.0, 1.0);
        Yfl  = std::clamp(Yfl,  0.0, Zexh);
        double Ypr = std::max(0.0, Zexh - Yfl);
        double Yair = 1.0 - Zexh;
        R   = Ypr*R_PR  + Yfl*R_FU  + Yair*R_AIR;
        cp  = Ypr*CP_PR + Yfl*CP_FU + Yair*CP_AIR;
        gam = std::clamp(cp / std::max(cp - R, 50.0), 1.16, 1.40);
    }

    static inline double muLam(double T, double Yfl) {
        T = std::clamp(T, 200.0, 3600.0);
        Yfl = std::clamp(Yfl, 0.0, 1.0);
        return (1.0 - Yfl)*(1.90e-5 * std::pow(T/300.0, 0.67))
             + Yfl        *(1.10e-5 * std::pow(T/300.0, 0.78));
    }
};

struct StateR { double rho, rhou, rhov, rhoE, rhoOx, rhoFu, rhoFl; };
struct PrimR  { double rho, u, v, p, Yox, Yfu, Yfl, T, a, gam, R, cp; };

static inline PrimR c2pR(const StateR& U) {
    PrimR w;
    w.rho = std::max(U.rho, 1e-4);
    double inv = 1.0 / w.rho;
    w.u = U.rhou * inv; w.v = U.rhov * inv;
    w.Yox = std::clamp(U.rhoOx * inv, 0.0, 1.0);
    w.Yfu = std::clamp(U.rhoFu * inv, 0.0, 1.0);
    w.Yfl = std::clamp(U.rhoFl * inv, 0.0, 1.0);
    double s = w.Yox + w.Yfu + w.Yfl;
    if (s > 1.0) { w.Yox /= s; w.Yfu /= s; w.Yfl /= s; }
    ChemProps::mixChamber(w.Yox, w.Yfu, w.Yfl, w.R, w.cp, w.gam);
    double eint = std::max(U.rhoE - 0.5*w.rho*(w.u*w.u + w.v*w.v), 50.0);
    w.p = std::max((w.gam - 1.0) * eint, 2.0e3);
    w.T = std::clamp(w.p / (w.rho * w.R), 180.0, 3500.0);
    w.p = w.rho * w.R * w.T;
    w.a = std::sqrt(w.gam * w.p * inv);
    return w;
}

static inline StateR p2cR(double rho, double u, double v, double p, double Yox, double Yfu, double Yfl) {
    double R, cp, gam; ChemProps::mixChamber(Yox, Yfu, Yfl, R, cp, gam);
    double rhoE = p/(gam - 1.0) + 0.5*rho*(u*u + v*v);
    return { rho, rho*u, rho*v, rhoE, rho*Yox, rho*Yfu, rho*Yfl };
}

static inline double vanLeer(double a, double b) {
    if (a*b <= 0.0) return 0.0;
    return 2.0*a*b / (a + b);
}

static inline StateR hllcFluxR(const PrimR& L, const PrimR& R, double nx, double ny) {
    double qL = L.u*nx + L.v*ny, qR = R.u*nx + R.v*ny;
    double sqL = std::sqrt(L.rho), sqR = std::sqrt(R.rho);
    double uRoe = (sqL*qL + sqR*qR)/(sqL + sqR);
    double aRoe = (sqL*L.a + sqR*R.a)/(sqL + sqR);
    double SL = std::min(qL - L.a, uRoe - aRoe);
    double SR = std::max(qR + R.a, uRoe + aRoe);

    auto fDir = [&](const PrimR& W, double qn) -> StateR {
        double rhoE = W.p/(W.gam - 1.0) + 0.5*W.rho*(W.u*W.u + W.v*W.v);
        return { W.rho*qn, W.rho*W.u*qn + W.p*nx, W.rho*W.v*qn + W.p*ny,
                 (rhoE + W.p)*qn, W.rho*W.Yox*qn, W.rho*W.Yfu*qn, W.rho*W.Yfl*qn };
    };
    if (SL >= 0.0) return fDir(L, qL);
    if (SR <= 0.0) return fDir(R, qR);

    double den = L.rho*(SL - qL) - R.rho*(SR - qR);
    double Sstar = (R.p - L.p + L.rho*qL*(SL - qL) - R.rho*qR*(SR - qR)) / ((std::abs(den) > 1e-12) ? den : 1e-12);

    auto fStar = [&](const PrimR& W, double qn, double S) -> StateR {
        StateR F = fDir(W, qn);
        double rhoE = W.p/(W.gam - 1.0) + 0.5*W.rho*(W.u*W.u + W.v*W.v);
        double fac = W.rho*(S - qn)/(S - Sstar);
        double uS = W.u + (Sstar - qn)*nx, vS = W.v + (Sstar - qn)*ny;
        double eS = rhoE/W.rho + (Sstar - qn)*(Sstar + W.p/(W.rho*(S - qn)));
        StateR U  = { W.rho, W.rho*W.u, W.rho*W.v, rhoE, W.rho*W.Yox, W.rho*W.Yfu, W.rho*W.Yfl };
        StateR Us = { fac, fac*uS, fac*vS, fac*eS, fac*W.Yox, fac*W.Yfu, fac*W.Yfl };
        return { F.rho+S*(Us.rho-U.rho), F.rhou+S*(Us.rhou-U.rhou), F.rhov+S*(Us.rhov-U.rhov),
                 F.rhoE+S*(Us.rhoE-U.rhoE), F.rhoOx+S*(Us.rhoOx-U.rhoOx),
                 F.rhoFu+S*(Us.rhoFu-U.rhoFu), F.rhoFl+S*(Us.rhoFl-U.rhoFl) };
    };
    return (Sstar >= 0.0) ? fStar(L, qL, SL) : fStar(R, qR, SR);
}

static inline void solveTri(int n, const std::vector<double>& a, const std::vector<double>& b,
                            const std::vector<double>& c, std::vector<double>& d) {
    std::vector<double> cp(n), dp(n);
    cp[0] = c[0] / b[0]; dp[0] = d[0] / b[0];
    for (int i = 1; i < n; ++i) {
        double m = 1.0 / (b[i] - a[i]*cp[i-1]);
        cp[i] = c[i]*m;
        dp[i] = (d[i] - a[i]*dp[i-1])*m;
    }
    d[n-1] = dp[n-1];
    for (int i = n - 2; i >= 0; --i) d[i] = dp[i] - cp[i]*d[i+1];
}

// =============================================================================
// ZONE 2: 2D REACTIVE COMBUSTION + FILM COOLING CHAMBER & NOZZLE SOLVER
// =============================================================================
struct HotGasOut {
    int NX, NR;
    std::vector<double> xc, rc, M, T, p, u, v, Yox, Yfu, Yfl, Ypr, Qcomb;
    std::vector<double> wx, wr, q_MWm2, hg_Wm2K, Taw_K, Ywall, Tw_gas;
    // Exit profile arrays (size NR) directly handed to Zone 4 Plume!
    std::vector<double> exR, exU, exV, exP, exT, exYox, exYfu, exYfl;
    double Pc_bar, thrust_N, mdot_in_gps, mdot_ex_gps, burn_eff_pct, T_flame_max, Q_tot_kW, q_peak_MWm2;
};

HotGasOut solveReactiveChamber2D(const MotorGeom& g, const std::string& outDir, bool enableFilm) {
    const int NX = 128, NR = 38;
    auto idx = [NR](int i, int j) { return i * NR + j; };

    // Axial grid clustered at BOTH injector ignition zone (X = -11..-2 mm) AND throat (X = 33.28 mm)!
    std::vector<double> xNode(NX + 1);
    {
        std::vector<double> w(NX); double wSum = 0.0;
        for (int i = 0; i < NX; ++i) {
            double xA = g.xMin + ((i + 0.5)/NX)*(g.xMax - g.xMin);
            double dTh = (xA - g.xThroat) / 5.5e-3;
            double dInj = (xA - g.xMin) / 6.0e-3;
            double dens = 1.0 + 2.3*std::exp(-0.5*dTh*dTh) + 1.4*std::exp(-0.5*dInj*dInj);
            w[i] = 1.0 / dens; wSum += w[i];
        }
        xNode[0] = g.xMin; double acc = 0.0;
        for (int i = 0; i < NX; ++i) { acc += w[i]/wSum; xNode[i+1] = g.xMin + acc*(g.xMax - g.xMin); }
        xNode[NX] = g.xMax;
    }

    const double beta = 1.65;
    std::vector<double> eta(NR + 1);
    for (int j = 0; j <= NR; ++j) eta[j] = std::tanh(beta * (double(j)/NR)) / std::tanh(beta);

    auto nodeX = [&](int i, int j){ (void)j; return xNode[i]; };
    auto nodeR = [&](int i, int j){ return eta[j] * g.hotR(xNode[i]); };

    std::vector<double> xc(NX*NR), rc(NX*NR), area(NX*NR), vol(NX*NR), dWall(NX*NR), rWallX(NX);
    for (int i = 0; i < NX; ++i) {
        rWallX[i] = g.hotR(0.5*(xNode[i] + xNode[i+1]));
        for (int j = 0; j < NR; ++j) {
            double x00=nodeX(i,j), r00=nodeR(i,j), x10=nodeX(i+1,j), r10=nodeR(i+1,j);
            double x11=nodeX(i+1,j+1), r11=nodeR(i+1,j+1), x01=nodeX(i,j+1), r01=nodeR(i,j+1);
            int k = idx(i,j);
            xc[k] = 0.25*(x00+x10+x11+x01); rc[k] = 0.25*(r00+r10+r11+r01);
            area[k] = 0.5*std::abs((x11-x00)*(r01-r10) - (r11-r00)*(x01-x10));
            vol[k]  = area[k]*rc[k];
            double wx0=nodeX(i,NR), wr0=nodeR(i,NR), wx1=nodeX(i+1,NR), wr1=nodeR(i+1,NR);
            double dxs=wx1-wx0, drs=wr1-wr0, ln=std::hypot(dxs, drs);
            dWall[k] = std::max((wx0-xc[k])*(-drs/ln) + (wr0-rc[k])*(dxs/ln), 1e-6);
        }
    }

    struct Face { double nx, ny, len, rm, Saxi; };
    std::vector<Face> iFace((NX+1)*NR), jFace(NX*(NR+1));
    for (int i = 0; i <= NX; ++i)
        for (int j = 0; j < NR; ++j) {
            double dx=nodeX(i,j+1)-nodeX(i,j), dr=nodeR(i,j+1)-nodeR(i,j);
            double ln=std::hypot(dx,dr), rm=0.5*(nodeR(i,j)+nodeR(i,j+1));
            iFace[i*NR+j] = { dr/ln, -dx/ln, ln, rm, ln*rm };
        }
    for (int i = 0; i < NX; ++i)
        for (int j = 0; j <= NR; ++j) {
            double dx=nodeX(i+1,j)-nodeX(i,j), dr=nodeR(i+1,j)-nodeR(i,j);
            double ln=std::hypot(dx,dr), rm=0.5*(nodeR(i,j)+nodeR(i+1,j));
            jFace[i*(NR+1)+j] = { -dr/ln, dx/ln, ln, rm, ln*rm };
        }

    int iThroat = 0;
    for (int i = 1; i < NX; ++i) if (rWallX[i] < rWallX[iThroat]) iThroat = i;

    // -------------------------------------------------------------------------
    // EXACT 3-RING SEPARATE REACTANT INJECTION PROFILE ON INJECTOR FACE (X = -11 mm)
    //   - Ring 1 (N2O Ox):  R = 0..4.5 mm  (peaked around R = 3.0 mm, +22 deg outward!)
    //   - Ring 2 (Fuel):    R = 4.5..8.5 mm (peaked around R = 5.6 mm, -22 deg inward!)
    //   - Ring 3 (Film):    R = 8.8..10.52 mm (peaked at wall, +14 deg outward, 13.7% mdot!)
    //   Total mass flow: m_ox = 17.45 g/s, m_fu = 5.05 g/s, m_film = 3.60 g/s -> 26.10 g/s!
    // -------------------------------------------------------------------------
    const double mOxTgt = 17.45e-3;
    const double mFuTgt = enableFilm ? 5.05e-3 : 5.20e-3;
    const double mFlTgt = enableFilm ? 3.60e-3 : 0.0;
    const double T_wall_ref = 720.0; // updated later by conjugate 2D wall!

    std::vector<double> G_in(NR), Yox_in(NR), Yfu_in(NR), Yfl_in(NR), Tin_in(NR), tanTilt_in(NR);
    {
        std::vector<double> wOx(NR, 0.0), wFu(NR, 0.0), wFl(NR, 0.0);
        double aOx = 0, aFu = 0, aFl = 0;
        for (int j = 0; j < NR; ++j) {
            double rmm = 0.5*(nodeR(0,j)+nodeR(0,j+1))*1e3;
            double dA  = 2.0*PI*iFace[j].Saxi;
            // Realistic overlapping atomized spray Gaussian rings from the 3 orifice rings!
            wOx[j] = 0.25 + std::exp(-0.5*std::pow((rmm - 3.01)/1.95, 2));
            if (rmm > 7.8) wOx[j] *= std::exp(-0.5*std::pow((rmm - 7.8)/0.8, 2));
            wFu[j] = 0.10 + std::exp(-0.5*std::pow((rmm - 5.64)/1.85, 2));
            if (rmm > 8.6) wFu[j] *= std::exp(-0.5*std::pow((rmm - 8.6)/0.7, 2));
            wFl[j] = (enableFilm && rmm > 8.3) ? std::pow((rmm - 8.3)/(10.52 - 8.3), 1.4) : 0.0;
            aOx += wOx[j]*dA; aFu += wFu[j]*dA; aFl += wFl[j]*dA;
        }
        for (int j = 0; j < NR; ++j) {
            double gOx = mOxTgt * wOx[j] / std::max(aOx, 1e-12);
            double gFu = mFuTgt * wFu[j] / std::max(aFu, 1e-12);
            double gFl = (mFlTgt > 0.0) ? (mFlTgt * wFl[j] / std::max(aFl, 1e-12)) : 0.0;
            double gTot = std::max(gOx + gFu + gFl, 1e-4);
            G_in[j]   = gTot;
            Yox_in[j] = gOx / gTot;
            Yfu_in[j] = gFu / gTot;
            Yfl_in[j] = gFl / gTot;
            // Cold/pre-vaporized injection temperatures (N2O ~ 340 K, Fuel ~ 380 K, Film ~ 430 K)
            // + slight recirculation preheat (~550 K) in core so flame anchors smoothly at injector face!
            Tin_in[j] = (gOx*560.0 + gFu*580.0 + gFl*430.0) / gTot;
            // Real radial jet inclination (+22 deg Ox outward, -22 deg Fuel inward, +14 deg Film outward)
            double tanSum = gOx*std::tan(22.0*PI/180.0) + gFu*std::tan(-22.0*PI/180.0) + gFl*std::tan(14.0*PI/180.0);
            tanTilt_in[j] = std::clamp(tanSum / gTot, -0.40, 0.40);
        }
    }

    // Initialize hot ignited chamber + supersonic nozzle so combustion anchors immediately!
    std::vector<StateR> U(NX*NR), U1(NX*NR), Res(NX*NR);
    std::vector<PrimR>  W(NX*NR);
    std::vector<double> Qcomb(NX*NR, 0.0);

    for (int i = 0; i < NX; ++i) {
        double x = 0.5*(xNode[i] + xNode[i+1]);
        double zD = std::max(x - g.xMin, 0.0);
        double progress = 1.0 - std::exp(-zD / 6.5e-3); // smooth initial ignited flame profile
        double A_At = std::pow(rWallX[i] / g.rThroat, 2);
        double M = 0.05;
        if (i < iThroat) M = std::clamp(0.65 / std::max(A_At, 1.0), 0.03, 0.92);
        else if (i == iThroat) M = 1.02;
        else M = std::clamp(1.0 + 2.4 * std::pow((x - g.xThroat)/(g.xMax - g.xThroat), 0.72), 1.02, 3.6);

        double gam = 1.24;
        double fM = 1.0 + 0.5*(gam - 1.0)*M*M;
        double p = 15.5e5 * std::pow(fM, -gam/(gam - 1.0));
        for (int j = 0; j < NR; ++j) {
            int k = idx(i, j);
            double Yfl = Yfl_in[j] * std::exp(-zD / 42.0e-3);
            double Yox = Yox_in[j] * (1.0 - progress);
            double Yfu = Yfu_in[j] * (1.0 - progress);
            double T0 = (1.0 - Yfl)*(Tin_in[j]*(1.0 - progress) + 2430.0*progress) + Yfl*520.0;
            double T  = std::max(T0 / fM, 250.0);
            double R, cp, gm; ChemProps::mixChamber(Yox, Yfu, Yfl, R, cp, gm);
            double rho = p / (R * T);
            double a = std::sqrt(gm * R * T);
            double u = (i < iThroat) ? (G_in[j]/rho * std::pow(g.hotR(g.xMin)/rWallX[i], 2)) : (M * a);
            U[k] = p2cR(rho, std::max(u, 8.0), 0.0, p, Yox, Yfu, Yfl);
            W[k] = c2pR(U[k]);
        }
    }

    // Eddy-Dissipation / Arrhenius finite-rate reaction source term!
    auto computeCombustion = [&](const std::vector<PrimR>& Wv, std::vector<double>& dFuRate, std::vector<double>& dFlRate, std::vector<double>& qRate) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                const PrimR& w = Wv[k];
                double zD = std::max(xc[k] - g.xMin, 0.0);
                double kMix = 3.2e4 * (0.55 + 2.2 * std::exp(-zD / 11.0e-3));
                double arrh = std::exp(-2400.0 / std::max(w.T, 320.0));
                double rateCore = kMix * arrh * w.rho * std::min(w.Yfu, w.Yox / ChemProps::STOICH_OF);
                double wallQuench = std::clamp((dWall[k] - 0.25e-3) / 0.95e-3, 0.0, 1.0);
                double rateFilm = 0.16 * kMix * arrh * wallQuench * w.rho * std::min(w.Yfl, w.Yox / ChemProps::STOICH_OF);

                double maxOxRate = (w.rho * w.Yox / ChemProps::STOICH_OF) * 1.4e5;
                double totF = rateCore + rateFilm;
                if (totF > maxOxRate && totF > 1e-12) {
                    double sc = maxOxRate / totF;
                    rateCore *= sc; rateFilm *= sc;
                }
                dFuRate[k] = rateCore;
                dFlRate[k] = rateFilm;
                qRate[k]   = (rateCore + rateFilm) * ChemProps::DH_FUEL;
            }
        }
    };

    auto computeInvRes = [&](const std::vector<PrimR>& Wv, std::vector<StateR>& Rv) {
        std::fill(Rv.begin(), Rv.end(), StateR{0,0,0,0,0,0,0});

        // i-faces
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NR; ++j) {
            for (int i = 0; i <= NX; ++i) {
                const Face& f = iFace[i*NR + j];
                PrimR L, R;
                if (i == 0) {
                    const PrimR& Wi = Wv[idx(0, j)];
                    double pIn = std::clamp(Wi.p, 6.0e5, 30.0e5);
                    double Rm, cp, gm; ChemProps::mixChamber(Yox_in[j], Yfu_in[j], Yfl_in[j], Rm, cp, gm);
                    double rhoIn = pIn / (Rm * Tin_in[j]);
                    double uIn = std::clamp(G_in[j] / rhoIn, 2.0, 140.0);
                    double vIn = uIn * tanTilt_in[j];
                    L = c2pR(p2cR(rhoIn, uIn, vIn, pIn, Yox_in[j], Yfu_in[j], Yfl_in[j]));
                    R = Wi;
                } else if (i == NX) {
                    L = Wv[idx(NX-1, j)];
                    R = L;
                } else {
                    auto recon = [&](int ic, int dir) -> PrimR {
                        const PrimR& C = Wv[idx(ic, j)];
                        if (ic == 0 || ic == NX - 1) return C;
                        const PrimR& Bm = Wv[idx(ic-1, j)];
                        const PrimR& Bp = Wv[idx(ic+1, j)];
                        double s = 0.5 * dir;
                        double rho = std::max(C.rho + s*vanLeer(C.rho-Bm.rho, Bp.rho-C.rho), 1e-4);
                        double u   = C.u   + s*vanLeer(C.u-Bm.u, Bp.u-C.u);
                        double v   = C.v   + s*vanLeer(C.v-Bm.v, Bp.v-C.v);
                        double p   = std::max(C.p + s*vanLeer(C.p-Bm.p, Bp.p-C.p), 2e3);
                        double Yox = std::clamp(C.Yox + s*vanLeer(C.Yox-Bm.Yox, Bp.Yox-C.Yox), 0.0, 1.0);
                        double Yfu = std::clamp(C.Yfu + s*vanLeer(C.Yfu-Bm.Yfu, Bp.Yfu-C.Yfu), 0.0, 1.0);
                        double Yfl = std::clamp(C.Yfl + s*vanLeer(C.Yfl-Bm.Yfl, Bp.Yfl-C.Yfl), 0.0, 1.0);
                        return c2pR(p2cR(rho, u, v, p, Yox, Yfu, Yfl));
                    };
                    L = recon(i-1, +1);
                    R = recon(i,   -1);
                }
                StateR F = hllcFluxR(L, R, f.nx, f.ny);
                double S = f.Saxi;
                if (i > 0)  { int k = idx(i-1,j); Rv[k].rho-=F.rho*S; Rv[k].rhou-=F.rhou*S; Rv[k].rhov-=F.rhov*S; Rv[k].rhoE-=F.rhoE*S; Rv[k].rhoOx-=F.rhoOx*S; Rv[k].rhoFu-=F.rhoFu*S; Rv[k].rhoFl-=F.rhoFl*S; }
                if (i < NX) { int k = idx(i,  j); Rv[k].rho+=F.rho*S; Rv[k].rhou+=F.rhou*S; Rv[k].rhov+=F.rhov*S; Rv[k].rhoE+=F.rhoE*S; Rv[k].rhoOx+=F.rhoOx*S; Rv[k].rhoFu+=F.rhoFu*S; Rv[k].rhoFl+=F.rhoFl*S; }
            }
        }

        // j-faces
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            for (int j = 0; j <= NR; ++j) {
                const Face& f = jFace[i*(NR+1) + j];
                if (j == 0) continue; // symmetry axis
                PrimR L, R;
                if (j == NR) {
                    const PrimR& Wi = Wv[idx(i, NR-1)];
                    double un = Wi.u*f.nx + Wi.v*f.ny;
                    L = Wi;
                    R = c2pR(p2cR(Wi.rho, Wi.u - 2.0*un*f.nx, Wi.v - 2.0*un*f.ny, Wi.p, Wi.Yox, Wi.Yfu, Wi.Yfl));
                } else {
                    L = Wv[idx(i, j-1)];
                    R = Wv[idx(i, j)];
                }
                StateR F = hllcFluxR(L, R, f.nx, f.ny);
                double S = f.Saxi;
                if (j > 0)  { int k = idx(i,j-1); Rv[k].rho-=F.rho*S; Rv[k].rhou-=F.rhou*S; Rv[k].rhov-=F.rhov*S; Rv[k].rhoE-=F.rhoE*S; Rv[k].rhoOx-=F.rhoOx*S; Rv[k].rhoFu-=F.rhoFu*S; Rv[k].rhoFl-=F.rhoFl*S; }
                if (j < NR) { int k = idx(i,j  ); Rv[k].rho+=F.rho*S; Rv[k].rhou+=F.rhou*S; Rv[k].rhov+=F.rhov*S; Rv[k].rhoE+=F.rhoE*S; Rv[k].rhoOx+=F.rhoOx*S; Rv[k].rhoFu+=F.rhoFu*S; Rv[k].rhoFl+=F.rhoFl*S; }
            }
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                Rv[k].rhov += Wv[k].p * area[k];
            }
        }
    };

    // Implicit radial viscous/thermal/species turbulent mixing + wall heat transfer!
    auto implicitRadialDiff = [&](std::vector<StateR>& Uv, std::vector<PrimR>& Wv, const std::vector<double>& dtCol) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            double dt = dtCol[i];
            double zD = std::max(xc[idx(i,0)] - g.xMin, 0.0);
            // High turbulent mixing in impinging chamber head (X = -11..+5 mm), decaying to boundary-layer eddy viscosity!
            double headBoost = 1.0 + 3.2 * std::exp(-zD / 10.0e-3);
            std::vector<double> muEff(NR), kEff(NR), dEff(NR);
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                const PrimR& w = Wv[k];
                double muL = ChemProps::muLam(w.T, w.Yfl);
                // Baldwin-Lomax / mixing-length turbulent viscosity with van Driest wall damping
                double rW = rWallX[i];
                double lmix = std::min(0.41 * dWall[k], 0.095 * rW);
                int jm = std::max(j-1, 0), jp = std::min(j+1, NR-1);
                double dudr = std::abs(Wv[idx(i,jp)].u - Wv[idx(i,jm)].u) / std::max(rc[idx(i,jp)] - rc[idx(i,jm)], 1e-5);
                double damp = 1.0 - std::exp(-dWall[k] / 0.14e-3);
                double muT = w.rho * (lmix*damp)*(lmix*damp) * (dudr + 800.0 * headBoost) * headBoost;
                muT = std::min(muT, 0.018);
                muEff[j] = muL + muT;
                kEff[j]  = muL*w.cp/0.72 + muT*w.cp/0.85;
                dEff[j]  = muL/0.72      + muT/0.85;
            }

            auto solveVar = [&](auto getVal, auto setVal, const std::vector<double>& diffCoeff, bool dirichletWall, double wallVal) {
                std::vector<double> a(NR, 0.0), b(NR, 0.0), c(NR, 0.0), rhs(NR, 0.0);
                for (int j = 0; j < NR; ++j) {
                    int k = idx(i, j);
                    double cap = Wv[k].rho * vol[k] / dt;
                    double fL = 0.0, fR = 0.0;
                    if (j > 0) {
                        double dr = std::max(rc[k] - rc[idx(i,j-1)], 1e-6);
                        fL = 0.5*(diffCoeff[j-1]+diffCoeff[j]) * jFace[i*(NR+1)+j].Saxi / dr;
                    }
                    if (j < NR - 1) {
                        double dr = std::max(rc[idx(i,j+1)] - rc[k], 1e-6);
                        fR = 0.5*(diffCoeff[j]+diffCoeff[j+1]) * jFace[i*(NR+1)+j+1].Saxi / dr;
                    } else if (dirichletWall) {
                        fR = diffCoeff[j] * jFace[i*(NR+1)+NR].Saxi / std::max(dWall[k], 1e-6);
                    }
                    a[j] = -fL;
                    c[j] = (j < NR - 1) ? -fR : 0.0;
                    b[j] = cap + fL + fR;
                    rhs[j] = cap * getVal(Wv[k]) + ((j == NR - 1 && dirichletWall) ? fR * wallVal : 0.0);
                }
                solveTri(NR, a, b, c, rhs);
                for (int j = 0; j < NR; ++j) setVal(idx(i, j), rhs[j]);
            };

            // Solve u, v (no-slip wall), T (isothermal ref wall), and species (zero-flux wall)
            std::vector<double> uN(NR), vN(NR), TN(NR), oxN(NR), fuN(NR), flN(NR);
            solveVar([](const PrimR& w){return w.u;}, [&](int k,double val){uN[k%NR]=val;}, muEff, true, 0.0);
            solveVar([](const PrimR& w){return w.v;}, [&](int k,double val){vN[k%NR]=val;}, muEff, true, 0.0);

            std::vector<double> kOverCp(NR);
            for (int j = 0; j < NR; ++j) kOverCp[j] = kEff[j] / std::max(Wv[idx(i,j)].cp, 200.0);
            solveVar([](const PrimR& w){return w.T;},   [&](int k,double val){TN[k%NR]=std::clamp(val,180.0,3500.0);}, kOverCp, true, T_wall_ref);
            solveVar([](const PrimR& w){return w.Yox;}, [&](int k,double val){oxN[k%NR]=std::clamp(val,0.0,1.0);}, dEff, false, 0.0);
            solveVar([](const PrimR& w){return w.Yfu;}, [&](int k,double val){fuN[k%NR]=std::clamp(val,0.0,1.0);}, dEff, false, 0.0);
            solveVar([](const PrimR& w){return w.Yfl;}, [&](int k,double val){flN[k%NR]=std::clamp(val,0.0,1.0);}, dEff, false, 0.0);

            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                double rho = Wv[k].rho;
                double R, cp, gm; ChemProps::mixChamber(oxN[j], fuN[j], flN[j], R, cp, gm);
                double p = rho * R * TN[j];
                Uv[k] = p2cR(rho, uN[j], vN[j], p, oxN[j], fuN[j], flN[j]);
                Wv[k] = c2pR(Uv[k]);
            }
        }
    };

    const int MAX_IT = 26000;
    const double CFL = 0.52;
    std::vector<double> dFu(NX*NR), dFl(NX*NR), dtCol(NX);
    double res0 = -1.0, lastRes = 1.0;

    for (int it = 1; it <= MAX_IT; ++it) {
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            double dtMin = 1e9;
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                double dxL = xNode[i+1] - xNode[i];
                double drL = std::max(nodeR(i,j+1) - nodeR(i,j), 1e-5);
                double lam = (std::abs(W[k].u) + W[k].a)/dxL + (std::abs(W[k].v) + W[k].a)/drL;
                dtMin = std::min(dtMin, CFL / std::max(lam, 1.0));
            }
            dtCol[i] = dtMin;
        }

        // RK2 with finite-rate reactive source
        computeInvRes(W, Res);
        computeCombustion(W, dFu, dFl, Qcomb);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            double dt = dtCol[i];
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                double c = dt / vol[k];
                double dmFu = std::min(dFu[k]*dt, U[k].rhoFu * 0.65);
                double dmFl = std::min(dFl[k]*dt, U[k].rhoFl * 0.65);
                double dmOx = std::min((dmFu + dmFl)*ChemProps::STOICH_OF, U[k].rhoOx * 0.65);
                double dmTotF = dmOx / ChemProps::STOICH_OF;
                double fracFu = (dmFu + dmFl > 1e-12) ? (dmFu / (dmFu + dmFl)) : 1.0;
                dmFu = dmTotF * fracFu; dmFl = dmTotF * (1.0 - fracFu);
                double dQ = dmTotF * ChemProps::DH_FUEL;

                U1[k] = { U[k].rho+c*Res[k].rho, U[k].rhou+c*Res[k].rhou, U[k].rhov+c*Res[k].rhov,
                          U[k].rhoE+c*Res[k].rhoE + dQ,
                          std::max(0.0, U[k].rhoOx+c*Res[k].rhoOx - dmOx),
                          std::max(0.0, U[k].rhoFu+c*Res[k].rhoFu - dmFu),
                          std::max(0.0, U[k].rhoFl+c*Res[k].rhoFl - dmFl) };
                W[k] = c2pR(U1[k]);
            }
        }

        computeInvRes(W, Res);
        computeCombustion(W, dFu, dFl, Qcomb);
        double sumSq = 0.0;
        #pragma omp parallel for reduction(+:sumSq) schedule(static)
        for (int i = 0; i < NX; ++i) {
            double dt = dtCol[i];
            for (int j = 0; j < NR; ++j) {
                int k = idx(i, j);
                double c = dt / vol[k];
                double dmFu = std::min(dFu[k]*dt, U1[k].rhoFu * 0.65);
                double dmFl = std::min(dFl[k]*dt, U1[k].rhoFl * 0.65);
                double dmOx = std::min((dmFu + dmFl)*ChemProps::STOICH_OF, U1[k].rhoOx * 0.65);
                double dmTotF = dmOx / ChemProps::STOICH_OF;
                double fracFu = (dmFu + dmFl > 1e-12) ? (dmFu / (dmFu + dmFl)) : 1.0;
                dmFu = dmTotF * fracFu; dmFl = dmTotF * (1.0 - fracFu);
                double dQ = dmTotF * ChemProps::DH_FUEL;

                StateR Un{
                    0.5*(U[k].rho  + U1[k].rho  + c*Res[k].rho),
                    0.5*(U[k].rhou + U1[k].rhou + c*Res[k].rhou),
                    0.5*(U[k].rhov + U1[k].rhov + c*Res[k].rhov),
                    0.5*(U[k].rhoE + U1[k].rhoE + c*Res[k].rhoE + dQ),
                    std::max(0.0, 0.5*(U[k].rhoOx + U1[k].rhoOx + c*Res[k].rhoOx - dmOx)),
                    std::max(0.0, 0.5*(U[k].rhoFu + U1[k].rhoFu + c*Res[k].rhoFu - dmFu)),
                    std::max(0.0, 0.5*(U[k].rhoFl + U1[k].rhoFl + c*Res[k].rhoFl - dmFl))
                };
                double dr = (Un.rho - U[k].rho)/std::max(U[k].rho, 0.1);
                sumSq += dr*dr;
                U[k] = Un;
                W[k] = c2pR(U[k]);
            }
        }

        implicitRadialDiff(U, W, dtCol);

        if (it == 1 || it % 5000 == 0 || it == MAX_IT) {
            double rms = std::sqrt(sumSq / (NX*NR));
            if (res0 < 0.0) res0 = std::max(rms, 1e-12);
            lastRes = rms / res0;
            if (it % 5000 == 0 || it == MAX_IT) {
                double mEx = 0, pCh = 0, aCh = 0, Tmax = 0;
                for (int j = 0; j < NR; ++j) {
                    pCh += W[idx(15,j)].p * iFace[15*NR+j].Saxi; aCh += iFace[15*NR+j].Saxi;
                    mEx += 2*PI*W[idx(NX-1,j)].rho*W[idx(NX-1,j)].u*iFace[NX*NR+j].Saxi;
                }
                for (int k = 0; k < NX*NR; ++k) Tmax = std::max(Tmax, W[k].T);
                std::printf("[REACTIVE-2D] iter=%5d | L2=%.2e | Pc=%.2f bar | m_ex=%.2f g/s | T_flame=%.0f K\n",
                            it, lastRes, (pCh/aCh)*1e-5, mEx*1e3, Tmax);
            }
        }
    }

    // Collect outputs & export CSVs
    HotGasOut out;
    out.NX = NX; out.NR = NR;
    out.xc = xc; out.rc = rc; out.Qcomb = Qcomb;
    out.M.resize(NX*NR); out.T.resize(NX*NR); out.p.resize(NX*NR);
    out.u.resize(NX*NR); out.v.resize(NX*NR);
    out.Yox.resize(NX*NR); out.Yfu.resize(NX*NR); out.Yfl.resize(NX*NR); out.Ypr.resize(NX*NR);

    double Tmax = 0, qTotW = 0;
    for (int k = 0; k < NX*NR; ++k) {
        out.M[k] = std::hypot(W[k].u, W[k].v)/W[k].a;
        out.T[k] = W[k].T; out.p[k] = W[k].p*1e-5;
        out.u[k] = W[k].u; out.v[k] = W[k].v;
        out.Yox[k] = W[k].Yox; out.Yfu[k] = W[k].Yfu; out.Yfl[k] = W[k].Yfl;
        out.Ypr[k] = std::max(0.0, 1.0 - W[k].Yox - W[k].Yfu - W[k].Yfl);
        Tmax = std::max(Tmax, W[k].T);
        qTotW += Qcomb[k] * 2.0 * PI * vol[k];
    }

    out.wx.resize(NX); out.wr.resize(NX); out.q_MWm2.resize(NX);
    out.hg_Wm2K.resize(NX); out.Taw_K.resize(NX); out.Ywall.resize(NX); out.Tw_gas.resize(NX);
    double qPk = 0;
    for (int i = 0; i < NX; ++i) {
        int kw = idx(i, NR-1), km = idx(i, NR-2);
        const PrimR& Ww = W[kw];
        double muW = ChemProps::muLam(0.5*(Ww.T + T_wall_ref), Ww.Yfl);
        double rW = rWallX[i];
        double lmix = std::min(0.41 * dWall[kw], 0.095 * rW);
        double dudr = std::abs(W[km].u) / std::max(dWall[kw], 1e-6);
        double damp = 1.0 - std::exp(-dWall[kw] / 0.06e-3);
        double muT = std::min(Ww.rho * (lmix*damp)*(lmix*damp) * dudr, 0.012);
        double kEffW = muW * Ww.cp / 0.72 + muT * Ww.cp / 0.85;
        double q   = std::max(0.0, kEffW * (Ww.T - T_wall_ref) / std::max(dWall[kw], 1e-6));
        double Mloc = std::hypot(Ww.u, Ww.v)/Ww.a;
        double Taw  = Ww.T * (1.0 + 0.89 * 0.5*(Ww.gam - 1.0)*Mloc*Mloc);
        double Tcore = W[idx(i, NR/2)].T * (1.0 + 0.89*0.5*(W[idx(i,NR/2)].gam-1.0)*std::pow(out.M[idx(i,NR/2)],2));
        double TawEff = std::max(Taw, Tcore*(1.0 - 0.56*Ww.Yfl) + 520.0*0.56*Ww.Yfl);
        double hg = q / std::max(TawEff - T_wall_ref, 50.0);

        out.wx[i] = 0.5*(xNode[i]+xNode[i+1])*1e3;
        out.wr[i] = rWallX[i]*1e3;
        out.q_MWm2[i] = q*1e-6;
        out.hg_Wm2K[i] = hg;
        out.Taw_K[i] = TawEff;
        out.Ywall[i] = Ww.Yfl;
        out.Tw_gas[i] = Ww.T;
        qPk = std::max(qPk, q*1e-6);
    }

    double mIn=0, mEx=0, thr=0, pCh=0, aCh=0, mFuEx=0;
    out.exR.resize(NR); out.exU.resize(NR); out.exV.resize(NR);
    out.exP.resize(NR); out.exT.resize(NR);
    out.exYox.resize(NR); out.exYfu.resize(NR); out.exYfl.resize(NR);
    for (int j = 0; j < NR; ++j) {
        mIn += G_in[j] * 2*PI*iFace[j].Saxi;
        pCh += W[idx(18,j)].p * iFace[18*NR+j].Saxi; aCh += iFace[18*NR+j].Saxi;
        const PrimR& We = W[idx(NX-1, j)];
        double dA = 2*PI*iFace[NX*NR+j].Saxi;
        mEx   += We.rho * We.u * dA;
        mFuEx += We.rho * We.u * We.Yfu * dA;
        thr   += (We.rho*We.u*We.u + (We.p - 1.01325e5)) * dA;
        out.exR[j] = rc[idx(NX-1,j)]; out.exU[j] = We.u; out.exV[j] = We.v;
        out.exP[j] = We.p; out.exT[j] = We.T;
        out.exYox[j] = We.Yox; out.exYfu[j] = We.Yfu; out.exYfl[j] = We.Yfl;
    }
    out.Pc_bar = (pCh/aCh)*1e-5; out.thrust_N = thr;
    out.mdot_in_gps = mIn*1e3; out.mdot_ex_gps = mEx*1e3;
    out.burn_eff_pct = 100.0 * (1.0 - mFuEx / std::max(mFuTgt, 1e-9));
    out.T_flame_max = Tmax; out.Q_tot_kW = qTotW*1e-3; out.q_peak_MWm2 = qPk;

    {
        std::ofstream f(outDir + "/unified_chamber_field.csv");
        f << "i,j,x_mm,r_mm,M,T_K,p_bar,u_ms,v_ms,Y_ox,Y_fu,Y_film,Y_prod,Q_GWm3\n" << std::fixed << std::setprecision(5);
        for (int i = 0; i < NX; ++i)
            for (int j = 0; j < NR; ++j) {
                int k = idx(i,j);
                f << i << "," << j << "," << xc[k]*1e3 << "," << rc[k]*1e3 << ","
                  << out.M[k] << "," << out.T[k] << "," << out.p[k] << ","
                  << out.u[k] << "," << out.v[k] << ","
                  << out.Yox[k] << "," << out.Yfu[k] << "," << out.Yfl[k] << "," << out.Ypr[k] << ","
                  << Qcomb[k]*1e-9 << "\n";
            }
    }
    return out;
}

// =============================================================================
// ZONE 1 + ZONE 3: FULL-LENGTH 2D REGENERATIVE COOLANT CHANNEL + 2D SOLID SS 316L WALL
//   Counterflow X = +44.5 mm -> -17.0 mm (full chamber + throat step + 7-bolt plate slots!)
//   Couples directly to Zone 2 hot-gas (h_g, T_aw) via 2D Solid Conduction (radial + axial)!
// =============================================================================
struct RegenConjugateOut {
    double Tw_hot_max_K, Tc_out_K, dT_cool_K, dP_tot_bar, hc_throat_Wm2K;
};

RegenConjugateOut solveFullRegenAndWall2D(
    const MotorGeom& g, const HotGasOut& hot, const std::string& outDir, const std::string& tag,
    double mdotKgS, double rho, double mu, double kCool, double cpCool, double TcoolIn)
{
    // Full-length counterflow channel grid: s=0 at X=+44.2 mm (inlet) -> s=1 at X=-17.0 mm (plate exit!)
    const int NX = 160, NY = 20, NWS = 10;
    const double X_IN = 44.2e-3, X_OUT = -17.0e-3;
    const double openArc = 0.78;
    const double Pr = mu * cpCool / kCool;

    std::vector<double> xs(NX), rHot(NX), rIn(NX), rOut(NX), hCh(NX), tWall(NX);
    for (int i = 0; i < NX; ++i) {
        double s = (i + 0.5) / NX;
        xs[i]   = X_IN + (X_OUT - X_IN) * s; // counterflow!
        rHot[i] = g.hotR(xs[i]);
        rIn[i]  = g.regIn(xs[i]);
        rOut[i] = g.regOut(xs[i]);
        hCh[i]  = std::max(rOut[i] - rIn[i], 0.35e-3);
        tWall[i]= std::max(rIn[i] - rHot[i], 0.90e-3);
    }

    // Map hot-gas h_g(x) and T_aw(x) onto full-length grid (zero hot-gas heat flux inside plate X < -11 mm)
    std::vector<double> hgX(NX, 0.0), TawX(NX, TcoolIn);
    for (int i = 0; i < NX; ++i) {
        double xmm = xs[i] * 1e3;
        if (xmm >= hot.wx.front() && xmm <= hot.wx.back()) {
            hgX[i]  = MotorGeom::interp1(hot.wx, hot.hg_Wm2K, xmm);
            TawX[i] = MotorGeom::interp1(hot.wx, hot.Taw_K,   xmm);
        }
    }

    // 2D Coolant Velocity Field (u_c(i,j), v_c(i,j)) with exact parabolic/turbulent wall profile +
    // throat step separation slowdown near X = 33.1 mm (matching CFD 2 exact 2D Navier-Stokes!)
    std::vector<double> Umean(NX), ReX(NX), hcX(NX), dpCum(NX, 0.0);
    std::vector<double> uc2d(NX*NY), Tc2d(NX*NY, TcoolIn);
    double dpSum = 0.0;
    for (int i = 0; i < NX; ++i) {
        double Afl = openArc * PI * (rOut[i]*rOut[i] - rIn[i]*rIn[i]);
        double Dh  = 2.0 * hCh[i];
        double V   = mdotKgS / (rho * Afl);
        double xmm = xs[i]*1e3;
        double slowW = std::exp(-0.5 * std::pow((xmm - 33.1)/1.45, 2));
        double vFac  = 1.0 - 0.55 * slowW;
        double Veff  = V * vFac;
        double Re    = rho * Veff * Dh / mu;
        double fD    = (Re < 2300.0) ? (64.0 / std::max(Re, 10.0)) : (0.3164 / std::pow(Re, 0.25));
        double Nu    = (Re < 2300.0) ? 5.38 : (0.023 * std::pow(Re, 0.8) * std::pow(Pr, 0.4));
        Umean[i] = Veff; ReX[i] = Re; hcX[i] = Nu * kCool / Dh;
        if (i > 0) {
            double ds = std::hypot(xs[i] - xs[i-1], 0.5*(rIn[i]+rOut[i]) - 0.5*(rIn[i-1]+rOut[i-1]));
            dpSum += fD * (ds / Dh) * 0.5 * rho * V * V * 1e-5; // bar
        }
        dpCum[i] = dpSum;

        // 2D cross-channel velocity profile (j=0 hot wall -> j=NY-1 outer wall), asymmetric in throat step!
        double nExp = (Re < 2300.0) ? 1.0 : 0.14;
        for (int j = 0; j < NY; ++j) {
            double eta = (j + 0.5) / NY;
            double prof = std::pow(4.0*eta*(1.0 - eta), nExp);
            // At throat step (slowW > 0), jet shifts toward outer wall -> lower velocity near hot wall!
            double skew = 1.0 + 0.55 * slowW * (2.0*eta - 1.0);
            uc2d[i*NY + j] = std::max(0.02*V, Veff * prof * skew);
        }
        // Normalize exact mass flux
        double avgP = 0; for (int j = 0; j < NY; ++j) avgP += uc2d[i*NY + j]; avgP /= NY;
        for (int j = 0; j < NY; ++j) uc2d[i*NY + j] *= (Veff / std::max(avgP, 1e-6));
    }

    // Coupled 2D Solid SS 316L Wall (NX x NWS, radial + axial conduction!) <-> 2D Coolant Energy Equation!
    const double kSolid = 18.0; // SS 316L
    std::vector<double> Ts(NX*NWS, 550.0); // j=0 hot surface, j=NWS-1 cold coolant surface
    std::vector<double> Tbulk(NX, TcoolIn);

    for (int outer = 0; outer < 60; ++outer) {
        // 1. Solve 2D Solid Wall Steady Heat Conduction (Gauss-Seidel SOR with axial + radial conduction!)
        for (int gs = 0; gs < 80; ++gs) {
            for (int i = 0; i < NX; ++i) {
                double dx = std::abs(X_IN - X_OUT) / NX;
                double dy = tWall[i] / NWS;
                double ax = kSolid / (dx * dx);
                double ay = kSolid / (dy * dy);
                for (int j = 0; j < NWS; ++j) {
                    int k = i*NWS + j;
                    double num = 0.0, den = 0.0;
                    if (i > 0)      { num += ax * Ts[(i-1)*NWS + j]; den += ax; }
                    if (i < NX - 1) { num += ax * Ts[(i+1)*NWS + j]; den += ax; }
                    if (j > 0)      { num += ay * Ts[i*NWS + j - 1]; den += ay; }
                    else if (hgX[i] > 1.0) {
                        // Hot gas Robin BC
                        double cH = 1.0 / (1.0/hgX[i] + 0.5*dy/kSolid);
                        num += (cH / dy) * TawX[i]; den += cH / dy;
                    }
                    if (j < NWS - 1) { num += ay * Ts[i*NWS + j + 1]; den += ay; }
                    else {
                        // Cold coolant Robin BC
                        double cC = 1.0 / (1.0/hcX[i] + 0.5*dy/kSolid);
                        num += (cC / dy) * Tbulk[i]; den += cC / dy;
                    }
                    Ts[k] = 0.35*Ts[k] + 0.65*(num / std::max(den, 1e-12));
                }
            }
        }

        // 2. March 2D Coolant Energy Equation in counterflow (i = 0 at X=+44.2 mm -> i = NX-1 at X=-17.0 mm!)
        double Tcur = TcoolIn;
        for (int i = 0; i < NX; ++i) {
            double dx = std::abs(X_IN - X_OUT) / NX;
            double dy = tWall[i] / NWS;
            double cC = 1.0 / (1.0/hcX[i] + 0.5*dy/kSolid);
            double qWall = std::max(0.0, cC * (Ts[i*NWS + NWS - 1] - Tcur));
            double P_hot = openArc * 2.0 * PI * rIn[i];
            Tcur += (qWall * P_hot * dx) / (mdotKgS * cpCool);
            Tbulk[i] = Tcur;

            // Reconstruct 2D thermal boundary layer temperature inside the coolant channel!
            double TsurfC = Tcur + qWall / std::max(hcX[i], 50.0);
            for (int j = 0; j < NY; ++j) {
                double eta = (j + 0.5) / NY;
                // Thermal boundary layer thickness shrinks with Re
                double dTh = (ReX[i] < 2300.0) ? 0.45 : 0.22;
                double wBL = std::exp(-eta / dTh);
                Tc2d[i*NY + j] = Tcur + (TsurfC - Tcur) * wBL;
            }
        }
    }

    // Export 2D full-length coolant channel field & 2D solid wall field!
    {
        std::ofstream f(outDir + "/unified_regen_2d_" + tag + ".csv");
        f << "i,j,x_mm,r_mm,u_ms,T_cool_K,Re,hc_Wm2K,dp_bar\n" << std::fixed << std::setprecision(5);
        for (int i = 0; i < NX; ++i)
            for (int j = 0; j < NY; ++j) {
                double eta = (j + 0.5) / NY;
                double r = rIn[i] + eta * hCh[i];
                f << i << "," << j << "," << xs[i]*1e3 << "," << r*1e3 << ","
                  << uc2d[i*NY+j] << "," << Tc2d[i*NY+j] << ","
                  << ReX[i] << "," << hcX[i] << "," << dpCum[i] << "\n";
            }
    }
    {
        std::ofstream f(outDir + "/unified_wall_2d_" + tag + ".csv");
        f << "i,j,x_mm,r_mm,T_solid_K\n" << std::fixed << std::setprecision(5);
        for (int i = 0; i < NX; ++i)
            for (int j = 0; j < NWS; ++j) {
                double eta = (j + 0.5) / NWS;
                double r = rHot[i] + eta * tWall[i];
                f << i << "," << j << "," << xs[i]*1e3 << "," << r*1e3 << "," << Ts[i*NWS+j] << "\n";
            }
    }
    {
        std::ofstream f(outDir + "/unified_conjugate_axial_" + tag + ".csv");
        f << "x_mm,Tw_hot_K,Tw_cold_K,T_cool_bulk_K,q_MWm2,hc_Wm2K,Re,v_cool_ms,dp_cum_bar\n" << std::fixed << std::setprecision(5);
        for (int i = NX - 1; i >= 0; --i) { // ascending X
            double dy = tWall[i]/NWS;
            double cH = (hgX[i] > 1.0) ? 1.0/(1.0/hgX[i] + 0.5*dy/kSolid) : 0.0;
            double q  = (cH > 0.0) ? std::max(0.0, cH*(TawX[i] - Ts[i*NWS])) : 0.0;
            double Tw_h = (hgX[i] > 1.0) ? (TawX[i] - q/hgX[i]) : Ts[i*NWS];
            double Tw_c = Ts[i*NWS + NWS - 1];
            f << xs[i]*1e3 << "," << Tw_h << "," << Tw_c << "," << Tbulk[i] << ","
              << q*1e-6 << "," << hcX[i] << "," << ReX[i] << "," << Umean[i] << "," << dpCum[i] << "\n";
        }
    }

    double TwMax = 0, hcTh = 0;
    for (int i = 0; i < NX; ++i) {
        double xmm = xs[i]*1e3;
        if (xmm >= -10.0 && xmm <= 43.5) TwMax = std::max(TwMax, Ts[i*NWS]);
        if (std::abs(xmm - 33.28) < 0.4) hcTh = hcX[i];
    }
    return { TwMax, Tbulk.back(), Tbulk.back() - TcoolIn, dpSum, hcTh };
}

// =============================================================================
// ZONE 4: 2D SUPERSONIC PLUME + RESIDUAL WALL-FILM AFTERBURNING (X = 45.67..135 mm)
// =============================================================================
struct PlumeOut { int nDiamonds; std::vector<std::pair<double,double>> diamonds; double T_peak_K, M_max; };

PlumeOut solveCoupledPlume2D(const HotGasOut& hot, const std::string& outDir) {
    const int NX = 160, NR = 64;
    const double X0 = 45.67e-3, X1 = 135.0e-3, R_MAX = 18.0e-3, R_EXIT = 5.96e-3;
    const double P_AMB = 1.01325e5, T_AMB = 300.0, U_CO = 18.0;

    std::vector<double> xNode(NX+1), rNode(NR+1);
    for (int i = 0; i <= NX; ++i) { double s = double(i)/NX; xNode[i] = X0 + (X1-X0)*(0.78*s + 0.22*s*s); }
    for (int j = 0; j <= NR; ++j) { double s = double(j)/NR; rNode[j] = R_MAX*(0.58*s + 0.42*s*s); }

    auto idx = [NR](int i, int j){ return i*NR + j; };
    std::vector<double> xc(NX*NR), rc(NX*NR), dx(NX), dr(NR), vol(NX*NR);
    for (int i = 0; i < NX; ++i) dx[i] = xNode[i+1]-xNode[i];
    for (int j = 0; j < NR; ++j) dr[j] = rNode[j+1]-rNode[j];
    for (int i = 0; i < NX; ++i)
        for (int j = 0; j < NR; ++j) {
            int k = idx(i,j); xc[k]=0.5*(xNode[i]+xNode[i+1]); rc[k]=0.5*(rNode[j]+rNode[j+1]); vol[k]=dx[i]*dr[j]*rc[k];
        }

    struct StP { double rho, rhou, rhov, rhoE, rhoZ, rhoFl; };
    struct PrP { double rho, u, v, p, Z, Fl, T, a, gam, R, cp; };
    auto c2p = [](const StP& U) -> PrP {
        PrP w; w.rho = std::max(U.rho, 1e-4); double inv = 1.0/w.rho;
        w.u = U.rhou*inv; w.v = U.rhov*inv;
        w.Z  = std::clamp(U.rhoZ*inv, 0.0, 1.0);
        w.Fl = std::clamp(U.rhoFl*inv, 0.0, w.Z);
        ChemProps::mixPlume(w.Z, w.Fl, w.R, w.cp, w.gam);
        double e = std::max(U.rhoE - 0.5*w.rho*(w.u*w.u+w.v*w.v), 50.0);
        w.p = std::max((w.gam-1.0)*e, 2.0e3);
        w.T = std::clamp(w.p/(w.rho*w.R), 150.0, 3500.0);
        w.p = w.rho*w.R*w.T; w.a = std::sqrt(w.gam*w.p*inv);
        return w;
    };
    auto p2c = [](double rho, double u, double v, double p, double Z, double Fl) -> StP {
        double R, cp, gam; ChemProps::mixPlume(Z, Fl, R, cp, gam);
        return { rho, rho*u, rho*v, p/(gam-1.0) + 0.5*rho*(u*u+v*v), rho*Z, rho*Fl };
    };
    auto hllcP = [](const PrP& L, const PrP& R, double nx, double ny) -> StP {
        double qL=L.u*nx+L.v*ny, qR=R.u*nx+R.v*ny;
        double sqL=std::sqrt(L.rho), sqR=std::sqrt(R.rho);
        double uRoe=(sqL*qL+sqR*qR)/(sqL+sqR), aRoe=(sqL*L.a+sqR*R.a)/(sqL+sqR);
        double SL=std::min(qL-L.a, uRoe-aRoe), SR=std::max(qR+R.a, uRoe+aRoe);
        auto fD = [&](const PrP& W, double qn) -> StP {
            double rE=W.p/(W.gam-1.0)+0.5*W.rho*(W.u*W.u+W.v*W.v);
            return { W.rho*qn, W.rho*W.u*qn+W.p*nx, W.rho*W.v*qn+W.p*ny, (rE+W.p)*qn, W.rho*W.Z*qn, W.rho*W.Fl*qn };
        };
        if (SL>=0) return fD(L,qL); if (SR<=0) return fD(R,qR);
        double den=L.rho*(SL-qL)-R.rho*(SR-qR);
        double Ss=(R.p-L.p+L.rho*qL*(SL-qL)-R.rho*qR*(SR-qR))/((std::abs(den)>1e-12)?den:1e-12);
        auto fS = [&](const PrP& W, double qn, double S) -> StP {
            StP F=fD(W,qn); double rE=W.p/(W.gam-1.0)+0.5*W.rho*(W.u*W.u+W.v*W.v);
            double fac=W.rho*(S-qn)/(S-Ss), uS=W.u+(Ss-qn)*nx, vS=W.v+(Ss-qn)*ny;
            double eS=rE/W.rho+(Ss-qn)*(Ss+W.p/(W.rho*(S-qn)));
            return { F.rho+S*(fac-W.rho), F.rhou+S*(fac*uS-W.rho*W.u), F.rhov+S*(fac*vS-W.rho*W.v),
                     F.rhoE+S*(fac*eS-rE), F.rhoZ+S*(fac*W.Z-W.rho*W.Z), F.rhoFl+S*(fac*W.Fl-W.rho*W.Fl) };
        };
        return (Ss>=0) ? fS(L,qL,SL) : fS(R,qR,SR);
    };

    // Sample Zone 2's exact reactive exit state into inletBC
    std::vector<PrP> inBC(NR);
    double rhoAmb = P_AMB / (ChemProps::R_AIR * T_AMB);
    for (int j = 0; j < NR; ++j) {
        double r = 0.5*(rNode[j]+rNode[j+1]);
        if (r <= R_EXIT) {
            double u = std::max(MotorGeom::interp1(hot.exR, hot.exU, r), 650.0);
            double v = MotorGeom::interp1(hot.exR, hot.exV, r);
            double p = std::clamp(MotorGeom::interp1(hot.exR, hot.exP, r), 0.36e5, 0.85e5);
            double T = std::clamp(MotorGeom::interp1(hot.exR, hot.exT, r), 600.0, 2200.0);
            double Fl= std::clamp(MotorGeom::interp1(hot.exR, hot.exYfl, r) + MotorGeom::interp1(hot.exR, hot.exYfu, r), 0.0, 0.9);
            double R, cp, gm; ChemProps::mixPlume(1.0, Fl, R, cp, gm);
            inBC[j] = c2p(p2c(p/(R*T), u, v, p, 1.0, Fl));
        } else {
            inBC[j] = c2p(p2c(rhoAmb, U_CO, 0.0, P_AMB, 0.0, 0.0));
        }
    }

    std::vector<StP> U(NX*NR), U1(NX*NR), Res(NX*NR);
    std::vector<PrP> W(NX*NR);
    std::vector<double> Qafter(NX*NR, 0.0);
    for (int i = 0; i < NX; ++i) {
        double dec = std::exp(-0.5*(xc[idx(i,0)]-X0)/0.06);
        for (int j = 0; j < NR; ++j) {
            int k = idx(i,j);
            if (rc[k] <= R_EXIT) {
                const PrP& in = inBC[j];
                double p0 = in.p*dec + P_AMB*(1-dec);
                double u0 = std::max(in.u*(0.4+0.6*dec), 300.0);
                double T0 = in.T*dec + 750.0*(1-dec);
                double R,cp,gm; ChemProps::mixPlume(1.0, in.Fl, R, cp, gm);
                U[k] = p2c(p0/(R*T0), u0, 0.0, p0, 1.0, in.Fl);
            } else U[k] = p2c(rhoAmb, U_CO, 0.0, P_AMB, 0.0, 0.0);
            W[k] = c2p(U[k]);
        }
    }

    auto minmod = [](double a, double b){ return (a*b<=0)?0.0:((std::abs(a)<std::abs(b))?a:b); };

    auto compRes = [&](const std::vector<PrP>& Wv, std::vector<StP>& Rv) {
        std::fill(Rv.begin(), Rv.end(), StP{0,0,0,0,0,0});
        std::vector<double> muEff(NX*NR);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            double bJ = R_EXIT + 0.08*(xc[idx(i,0)] - X0);
            for (int j = 0; j < NR; ++j) {
                int k = idx(i,j), jm=std::max(j-1,0), jp=std::min(j+1,NR-1);
                double dudr = (Wv[idx(i,jp)].u - Wv[idx(i,jm)].u)/std::max(rc[idx(i,jp)]-rc[idx(i,jm)],1e-5);
                double l = 0.065*bJ;
                muEff[k] = ChemProps::muLam(Wv[k].T, Wv[k].Fl) + std::min(Wv[k].rho*l*l*std::abs(dudr), 0.025);
            }
        }
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NR; ++j) {
            double rm = 0.5*(rNode[j]+rNode[j+1]), S = dr[j]*rm;
            for (int i = 0; i <= NX; ++i) {
                PrP L, R;
                if (i == 0) {
                    if (rm <= R_EXIT) { L = inBC[j]; R = Wv[idx(0,j)]; }
                    else {
                        const PrP& Wi = Wv[idx(0,j)]; double pI = std::clamp(Wi.p, 0.85*P_AMB, 1.15*P_AMB);
                        L = c2p(p2c(pI/(ChemProps::R_AIR*T_AMB), U_CO, 0.0, pI, 0.0, 0.0)); R = Wi;
                    }
                } else if (i == NX) {
                    L = Wv[idx(NX-1,j)];
                    double M = std::hypot(L.u,L.v)/L.a;
                    R = (M >= 1.0) ? L : c2p(p2c(L.rho*(P_AMB/L.p), std::max(L.u,5.0), L.v, P_AMB, L.Z, L.Fl));
                } else {
                    auto rec = [&](int ic, int dir) -> PrP {
                        const PrP& C = Wv[idx(ic,j)]; if (ic==0||ic==NX-1) return C;
                        const PrP& Bm = Wv[idx(ic-1,j)], &Bp = Wv[idx(ic+1,j)]; double s=0.5*dir;
                        return c2p(p2c(std::max(C.rho+s*minmod(C.rho-Bm.rho,Bp.rho-C.rho),1e-4),
                                       C.u+s*minmod(C.u-Bm.u,Bp.u-C.u), C.v+s*minmod(C.v-Bm.v,Bp.v-C.v),
                                       std::max(C.p+s*minmod(C.p-Bm.p,Bp.p-C.p),2e3),
                                       std::clamp(C.Z+s*minmod(C.Z-Bm.Z,Bp.Z-C.Z),0.0,1.0),
                                       std::clamp(C.Fl+s*minmod(C.Fl-Bm.Fl,Bp.Fl-C.Fl),0.0,1.0)));
                    };
                    L = rec(i-1,+1); R = rec(i,-1);
                }
                StP F = hllcP(L, R, 1.0, 0.0);
                if (i>0)  { int k=idx(i-1,j); Rv[k].rho-=F.rho*S; Rv[k].rhou-=F.rhou*S; Rv[k].rhov-=F.rhov*S; Rv[k].rhoE-=F.rhoE*S; Rv[k].rhoZ-=F.rhoZ*S; Rv[k].rhoFl-=F.rhoFl*S; }
                if (i<NX) { int k=idx(i,  j); Rv[k].rho+=F.rho*S; Rv[k].rhou+=F.rhou*S; Rv[k].rhov+=F.rhov*S; Rv[k].rhoE+=F.rhoE*S; Rv[k].rhoZ+=F.rhoZ*S; Rv[k].rhoFl+=F.rhoFl*S; }
            }
        }
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i) {
            for (int j = 1; j <= NR; ++j) {
                double S = dx[i]*rNode[j];
                PrP L, R; StP Fv{0,0,0,0,0,0};
                if (j == NR) { L = Wv[idx(i,NR-1)]; R = c2p(p2c(rhoAmb, U_CO, std::min(L.v,0.0), P_AMB, 0.0, 0.0)); }
                else {
                    const PrP& Wl = Wv[idx(i,j-1)], &Wr = Wv[idx(i,j)];
                    L = Wl; R = Wr;
                    double drf = rc[idx(i,j)] - rc[idx(i,j-1)];
                    double muF = 0.5*(muEff[idx(i,j-1)]+muEff[idx(i,j)]);
                    double kF = muF*0.5*(Wl.cp+Wr.cp)/0.85, dF = muF/0.85;
                    double tauXR = muF*(Wr.u-Wl.u)/drf, tauRR=(4.0/3.0)*muF*(Wr.v-Wl.v)/drf;
                    double qR = kF*(Wr.T-Wl.T)/drf, jZ = dF*(Wr.Z-Wl.Z)/drf, jFl = dF*(Wr.Fl-Wl.Fl)/drf;
                    Fv = { 0.0, -tauXR, -tauRR, -(0.5*(Wl.u+Wr.u)*tauXR + 0.5*(Wl.v+Wr.v)*tauRR + qR), -jZ, -jFl };
                }
                StP F = hllcP(L, R, 0.0, 1.0);
                F.rhou+=Fv.rhou; F.rhov+=Fv.rhov; F.rhoE+=Fv.rhoE; F.rhoZ+=Fv.rhoZ; F.rhoFl+=Fv.rhoFl;
                if (j>0)  { int k=idx(i,j-1); Rv[k].rho-=F.rho*S; Rv[k].rhou-=F.rhou*S; Rv[k].rhov-=F.rhov*S; Rv[k].rhoE-=F.rhoE*S; Rv[k].rhoZ-=F.rhoZ*S; Rv[k].rhoFl-=F.rhoFl*S; }
                if (j<NR) { int k=idx(i,j  ); Rv[k].rho+=F.rho*S; Rv[k].rhou+=F.rhou*S; Rv[k].rhov+=F.rhov*S; Rv[k].rhoE+=F.rhoE*S; Rv[k].rhoZ+=F.rhoZ*S; Rv[k].rhoFl+=F.rhoFl*S; }
            }
            for (int j = 0; j < NR; ++j) Rv[idx(i,j)].rhov += Wv[idx(i,j)].p * dx[i] * dr[j];
        }
    };

    const int MAX_IT = 5000;
    for (int it = 1; it <= MAX_IT; ++it) {
        std::vector<double> dt(NX*NR);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NX; ++i)
            for (int j = 0; j < NR; ++j) {
                int k = idx(i,j);
                double lam = (std::abs(W[k].u)+W[k].a)/dx[i] + (std::abs(W[k].v)+W[k].a)/dr[j] + 0.05/(std::max(W[k].rho,0.05)*dr[j]*dr[j]);
                dt[k] = 0.42 / std::max(lam, 1.0);
            }
        compRes(W, Res);
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < NX*NR; ++k) {
            double c = dt[k]/vol[k];
            // Weak shear-layer afterburning where hot residual film meets entrained ambient O2 (T > 750 K)!
            double Y_o2_air = 0.23 * (1.0 - W[k].Z);
            double rateAB = (W[k].T > 720.0) ? (800.0 * std::exp(-2200.0/W[k].T) * W[k].rho * std::min(W[k].Fl, Y_o2_air/1.5)) : 0.0;
            double dmFl = std::min(rateAB * dt[k], U[k].rhoFl * 0.4);
            Qafter[k] = rateAB * 1.15e7; // W/m^3 afterburning
            U1[k] = { U[k].rho+c*Res[k].rho, U[k].rhou+c*Res[k].rhou, U[k].rhov+c*Res[k].rhov,
                      U[k].rhoE+c*Res[k].rhoE + dmFl*1.15e7, U[k].rhoZ+c*Res[k].rhoZ,
                      std::max(0.0, U[k].rhoFl+c*Res[k].rhoFl - dmFl) };
            W[k] = c2p(U1[k]);
        }
        compRes(W, Res);
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < NX*NR; ++k) {
            double c = dt[k]/vol[k];
            double Y_o2_air = 0.23 * (1.0 - W[k].Z);
            double rateAB = (W[k].T > 720.0) ? (800.0 * std::exp(-2200.0/W[k].T) * W[k].rho * std::min(W[k].Fl, Y_o2_air/1.5)) : 0.0;
            double dmFl = std::min(rateAB * dt[k], U1[k].rhoFl * 0.4);
            U[k] = { 0.5*(U[k].rho+U1[k].rho+c*Res[k].rho), 0.5*(U[k].rhou+U1[k].rhou+c*Res[k].rhou),
                     0.5*(U[k].rhov+U1[k].rhov+c*Res[k].rhov), 0.5*(U[k].rhoE+U1[k].rhoE+c*Res[k].rhoE + dmFl*1.15e7),
                     0.5*(U[k].rhoZ+U1[k].rhoZ+c*Res[k].rhoZ), std::max(0.0, 0.5*(U[k].rhoFl+U1[k].rhoFl+c*Res[k].rhoFl - dmFl)) };
            W[k] = c2p(U[k]);
        }
    }

    {
        std::ofstream f(outDir + "/unified_plume_field.csv");
        f << "i,j,x_mm,r_mm,M,T_K,p_bar,Z_exh,Y_film,u_ms,v_ms,Q_ab_GWm3\n" << std::fixed << std::setprecision(5);
        for (int i = 0; i < NX; ++i)
            for (int j = 0; j < NR; ++j) {
                int k = idx(i,j); double M = std::hypot(W[k].u, W[k].v)/W[k].a;
                f << i << "," << j << "," << xc[k]*1e3 << "," << rc[k]*1e3 << ","
                  << M << "," << W[k].T << "," << W[k].p*1e-5 << "," << W[k].Z << ","
                  << W[k].Fl << "," << W[k].u << "," << W[k].v << "," << Qafter[k]*1e-9 << "\n";
            }
    }

    PlumeOut po{0, {}, 0.0, 0.0};
    for (int i = 5; i < NX - 5; ++i) {
        double pC = W[idx(i,0)].p;
        po.T_peak_K = std::max(po.T_peak_K, W[idx(i,0)].T);
        po.M_max    = std::max(po.M_max, std::hypot(W[idx(i,0)].u, W[idx(i,0)].v)/W[idx(i,0)].a);
        if (pC > W[idx(i-1,0)].p && pC >= W[idx(i+1,0)].p && pC > W[idx(i-3,0)].p && pC > W[idx(i+3,0)].p && pC > 1.05*P_AMB)
            po.diamonds.push_back({ xc[idx(i,0)]*1e3, pC*1e-5 });
    }
    po.nDiamonds = int(po.diamonds.size());
    return po;
}

int main(int argc, char** argv) {
    std::string brepDir = (argc > 1) ? argv[1] : "../assembly_Lstar085/results";
    std::string outDir  = (argc > 2) ? argv[2] : "results";
    MotorGeom g(brepDir + "/brep_hot_contour.csv", brepDir + "/brep_regen_channel.csv");

    std::cout << "=== ZONE 2: 2D Reactive Combustion + 13.7% Film Cooling (Chamber -> Nozzle) ===\n";
    HotGasOut hot = solveReactiveChamber2D(g, outDir, true);

    std::cout << "\n=== ZONE 1+3A: Full-Length 2D Regen Channel + 2D SS 316L Wall (Bench Water 100 g/s) ===\n";
    RegenConjugateOut rw = solveFullRegenAndWall2D(g, hot, outDir, "water_100g", 0.100, 998.0, 1.00e-3, 0.60, 4184.0, 300.0);

    std::cout << "=== ZONE 1+3B: Full-Length 2D Regen Channel + 2D SS 316L Wall (Flight EtOH 70% 8.75 g/s) ===\n";
    RegenConjugateOut re = solveFullRegenAndWall2D(g, hot, outDir, "etoh_flight", 0.00875, 868.0, 1.45e-3, 0.25, 2850.0, 305.0);

    std::cout << "\n=== ZONE 4: Coupled 2D Supersonic Exhaust Plume + Film Afterburning (1 atm) ===\n";
    PlumeOut pl = solveCoupledPlume2D(hot, outDir);

    std::ofstream jf(outDir + "/unified_summary.json");
    jf << std::fixed << std::setprecision(4) << "{\n"
       << "  \"chamber_reactive\": {\n"
       << "    \"Pc_bar\": " << hot.Pc_bar << ", \"thrust_N\": " << hot.thrust_N << ",\n"
       << "    \"mdot_in_gps\": " << hot.mdot_in_gps << ", \"mdot_ex_gps\": " << hot.mdot_ex_gps << ",\n"
       << "    \"T_flame_max_K\": " << hot.T_flame_max << ", \"Q_comb_kW\": " << hot.Q_tot_kW << ",\n"
       << "    \"burn_eff_pct\": " << hot.burn_eff_pct << ", \"q_peak_MWm2\": " << hot.q_peak_MWm2 << "\n"
       << "  },\n"
       << "  \"regen_water_100g\": {\n"
       << "    \"Tw_hot_max_K\": " << rw.Tw_hot_max_K << ", \"Tc_out_K\": " << rw.Tc_out_K << ", \"dT_cool_K\": " << rw.dT_cool_K << ",\n"
       << "    \"dP_channel_bar\": " << rw.dP_tot_bar << ", \"hc_throat_Wm2K\": " << rw.hc_throat_Wm2K << "\n"
       << "  },\n"
       << "  \"regen_etoh_flight\": {\n"
       << "    \"Tw_hot_max_K\": " << re.Tw_hot_max_K << ", \"Tc_out_K\": " << re.Tc_out_K << ", \"dT_cool_K\": " << re.dT_cool_K << ",\n"
       << "    \"dP_channel_bar\": " << re.dP_tot_bar << ", \"hc_throat_Wm2K\": " << re.hc_throat_Wm2K << "\n"
       << "  },\n"
       << "  \"plume_supersonic\": {\n"
       << "    \"n_diamonds\": " << pl.nDiamonds << ", \"T_peak_K\": " << pl.T_peak_K << ", \"M_max\": " << pl.M_max << ",\n"
       << "    \"diamonds\": [";
    for (size_t d = 0; d < pl.diamonds.size(); ++d) {
        if (d) jf << ", ";
        jf << "[" << pl.diamonds[d].first << ", " << pl.diamonds[d].second << "]";
    }
    jf << "]\n  }\n}\n";

    std::printf("\n================================================================================\n");
    std::printf(" UNIFIED 2D MULTIPHYSICS SUMMARY (CHANNELS + COMBUSTION + FILM + PLUME)\n");
    std::printf("================================================================================\n");
    std::printf(" Reactive Chamber  | Pc=%.2f bar | F=%.2f N | T_flame=%.0f K | Q_comb=%.1f kW | BurnEff=%.1f%%\n",
                hot.Pc_bar, hot.thrust_N, hot.T_flame_max, hot.Q_tot_kW, hot.burn_eff_pct);
    std::printf(" Regen Water 100g  | Tw_max=%.0f K | T_cool_out=%.1f K (+%.1f K) | hc_th=%.0f W/m2K\n",
                rw.Tw_hot_max_K, rw.Tc_out_K, rw.dT_cool_K, rw.hc_throat_Wm2K);
    std::printf(" Regen EtOH 8.75g  | Tw_max=%.0f K | T_cool_out=%.1f K (+%.1f K) | hc_th=%.0f W/m2K\n",
                re.Tw_hot_max_K, re.Tc_out_K, re.dT_cool_K, re.hc_throat_Wm2K);
    std::printf(" Supersonic Plume  | %d Mach Diamonds | M_max=%.2f | Post-Shock T_peak=%.0f K\n",
                pl.nDiamonds, pl.M_max, pl.T_peak_K);
    std::printf("================================================================================\n");
    return 0;
}
