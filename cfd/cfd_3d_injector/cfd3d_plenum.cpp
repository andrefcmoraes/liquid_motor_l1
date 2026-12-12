// =============================================================================
// CFD 3D-A — True 3D Viscous Navier-Stokes FVM in the Annular Fuel+Film Plenum
//   - Exact 3D cylindrical geometry of the 7-Bolt Injector Plate annular plenum:
//       R in [4.60, 10.15] mm | Theta in [0, 360°) | X in [-17.00, -14.50] mm
//   - Real physical Block 15b_v7 asymmetric inlet: 1× Ø 1.00 mm Fuel jet at
//       (R = 8.00 mm, theta = 0°) injecting Etanol 70% @ 8.75 g/s (~18.3 m/s)
//   - Floor X = -14.50 mm: 12 exact pressure-driven orifice outlets
//       (4× Fuel Ø 0.95 mm @ R = 7.05 mm + 8× Film Ø 0.55 mm @ R = 8.95 mm)
//   - Compares Phase = 0.0° (original, jet directly hits Fuel#0/Film#0)
//         vs. Phase = +22.5° (rotated, jet impinges on solid plenum floor!)
//   - Exports: 3D ParaView .vtk, mid-plane/floor CSVs, per-orifice flow JSON!
// =============================================================================

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct OrificeDesc {
    std::string name;
    bool   isFilm;
    double r_mm, th_deg, dia_mm, area_m2;
    double mdot_gps = 0.0, p_up_bar = 0.0, v_exit_ms = 0.0;
};

struct PlenumResult {
    double phase_deg;
    double dp_inlet_to_plenum_bar;
    double mdot_in_gps, mdot_out_gps, film_share_pct;
    double fuel_max_min_ratio, film_max_min_ratio;
    double fuel_std_pct, film_std_pct;
    double res_final;
    std::vector<OrificeDesc> orifices;
};

PlenumResult runPlenum3D(const std::string& outDir, const std::string& tag, double phaseDeg, bool writeVtk) {
    // 3D Cylindrical mesh: (i = r, j = theta periodic, k = x from inlet X=-17.0 to floor X=-14.5 mm)
    const int NR = 16, NT = 96, NX = 12;
    const double R_IN = 4.60e-3, R_OUT = 10.15e-3;
    const double X_IN = -17.00e-3, X_FL = -14.50e-3;
    const double dr = (R_OUT - R_IN) / NR;
    const double dth = (2.0 * PI) / NT;
    const double dx = (X_FL - X_IN) / NX;

    // Etanol 70% liquid properties & operating point
    const double rho = 868.0;       // kg/m³
    const double mu  = 1.45e-3;     // Pa·s
    const double nuL = mu / rho;
    const double mdotTarget = 8.75e-3; // kg/s total Fuel + Film
    const double Cd_orif = 0.70;
    const double Pc_ref  = 15.52e5; // Pa chamber reference pressure

    auto id = [NT, NX](int i, int j, int k) {
        int jp = ((j % NT) + NT) % NT;
        return (i * NT + jp) * NX + k;
    };

    const int NCELL = NR * NT * NX;
    std::vector<double> rC(NR), thC(NT), xC(NX), vol(NCELL);
    for (int i = 0; i < NR; ++i) rC[i] = R_IN + (i + 0.5) * dr;
    for (int j = 0; j < NT; ++j) thC[j] = (j + 0.5) * dth;
    for (int k = 0; k < NX; ++k) xC[k] = X_IN + (k + 0.5) * dx;
    for (int i = 0; i < NR; ++i)
        for (int j = 0; j < NT; ++j)
            for (int k = 0; k < NX; ++k)
                vol[id(i, j, k)] = rC[i] * dr * dth * dx;

    // Build 12 exact orifice definitions on floor X = -14.50 mm
    std::vector<OrificeDesc> orifs;
    for (int m = 0; m < 4; ++m) {
        double th = std::fmod(phaseDeg + m * 90.0 + 360.0, 360.0);
        orifs.push_back({"Fuel_" + std::to_string(m + 1), false, 7.05, th, 0.95, 0.25 * PI * 0.95e-3 * 0.95e-3});
    }
    for (int m = 0; m < 8; ++m) {
        double th = std::fmod(phaseDeg + m * 45.0 + 360.0, 360.0);
        orifs.push_back({"Film_" + std::to_string(m + 1), true,  8.95, th, 0.55, 0.25 * PI * 0.55e-3 * 0.55e-3});
    }

    // Map inlet jet (Block 15b_v7 single Ø 1.00 mm hole @ R = 8.00 mm, theta = 0°) onto k = 0 face!
    std::vector<double> inWeight(NR * NT, 0.0);
    double inAreaEff = 0.0;
    for (int i = 0; i < NR; ++i) {
        for (int j = 0; j < NT; ++j) {
            double y = rC[i] * std::cos(thC[j]), z = rC[i] * std::sin(thC[j]);
            double dist = std::hypot(y - 8.00e-3, z - 0.0);
            double w = std::exp(-0.5 * std::pow(dist / 0.42e-3, 2.0));
            if (dist < 0.95e-3) {
                inWeight[i * NT + j] = w;
                inAreaEff += w * rC[i] * dr * dth;
            }
        }
    }
    // Scale inlet velocity so exact integral(rho * ux_in * dA) == mdotTarget!
    double uJetPeak = mdotTarget / (rho * std::max(inAreaEff, 1e-12));

    // Map each of the 12 floor orifices onto k = NX - 1 cells with exact effective CdA weights!
    std::vector<int> cellOrifId(NR * NT, -1);
    std::vector<double> cellOrifW(NR * NT, 0.0);
    std::vector<double> orifWSum(orifs.size(), 0.0);
    for (size_t o = 0; o < orifs.size(); ++o) {
        double oy = orifs[o].r_mm * 1e-3 * std::cos(orifs[o].th_deg * PI / 180.0);
        double oz = orifs[o].r_mm * 1e-3 * std::sin(orifs[o].th_deg * PI / 180.0);
        double rad = std::max(0.55 * orifs[o].dia_mm * 1e-3, 0.42e-3);
        int bestI = 0, bestJ = 0; double bestD = 1e9;
        for (int i = 0; i < NR; ++i) {
            for (int j = 0; j < NT; ++j) {
                double y = rC[i] * std::cos(thC[j]), z = rC[i] * std::sin(thC[j]);
                double d = std::hypot(y - oy, z - oz);
                if (d < bestD) { bestD = d; bestI = i; bestJ = j; }
                if (d < rad) {
                    double w = std::exp(-0.5 * std::pow(d / (0.55 * rad), 2.0));
                    if (w > cellOrifW[i * NT + j]) {
                        cellOrifId[i * NT + j] = int(o);
                        cellOrifW[i * NT + j]  = w;
                    }
                }
            }
        }
        // Guarantee at least the nearest cell is mapped
        if (cellOrifId[bestI * NT + bestJ] < 0) {
            cellOrifId[bestI * NT + bestJ] = int(o);
            cellOrifW[bestI * NT + bestJ]  = 1.0;
        }
    }
    for (int ij = 0; ij < NR * NT; ++ij)
        if (cellOrifId[ij] >= 0) orifWSum[cellOrifId[ij]] += cellOrifW[ij];

    // Effective kinematic pressure p = (P - Pc_ref) / rho [m²/s²], initialized near equilibrium
    std::vector<double> ur(NCELL, 0.0), ut(NCELL, 0.0), ux(NCELL, 0.0), p(NCELL, 8.5);
    std::vector<double> Rr(NCELL), Rt(NCELL), Rx(NCELL), Rp(NCELL);

    // Chorin artificial compressibility wave speed betaAC (matched to plenum circulation ~3-12 m/s)
    const double betaAC = 225.0; // c_ac = 15 m/s -> fast pressure propagation across 360° annulus!
    const double cWaveMax = 22.0;
    const double nuEffConst = nuL * 18.0; // Turbulent mixing eddy viscosity in jet impingement plenum (Re_jet ~ 11,000)
    const int MAX_IT = 12000;
    double res0 = -1.0, lastRes = 1.0;

    // Conservative 3D Chorin AC FVM (Rusanov flux + centered viscous diffusion + centrifugal/Coriolis cylindrical terms)
    for (int it = 1; it <= MAX_IT; ++it) {
        std::fill(Rr.begin(), Rr.end(), 0.0);
        std::fill(Rt.begin(), Rt.end(), 0.0);
        std::fill(Rx.begin(), Rx.end(), 0.0);
        std::fill(Rp.begin(), Rp.end(), 0.0);

        // 1. Radial i-faces (walls at i = 0 [R_IN] and i = NR [R_OUT])
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NT; ++j) {
            for (int k = 0; k < NX; ++k) {
                for (int i = 0; i <= NR; ++i) {
                    double rF = R_IN + i * dr;
                    double S  = rF * dth * dx;
                    double Fp = 0, Fr = 0, Ft = 0, Fx = 0;
                    if (i == 0) {
                        int cR = id(0, j, k);
                        Fr = p[cR] - nuEffConst * (ur[cR] / (0.5 * dr));
                        Ft = -nuEffConst * (ut[cR] / (0.5 * dr));
                        Fx = -nuEffConst * (ux[cR] / (0.5 * dr));
                        Rr[cR] += Fr * S; Rt[cR] += Ft * S; Rx[cR] += Fx * S;
                    } else if (i == NR) {
                        int cL = id(NR - 1, j, k);
                        Fr = p[cL] + nuEffConst * (ur[cL] / (0.5 * dr));
                        Ft =  nuEffConst * (ut[cL] / (0.5 * dr));
                        Fx =  nuEffConst * (ux[cL] / (0.5 * dr));
                        Rr[cL] -= Fr * S; Rt[cL] -= Ft * S; Rx[cL] -= Fx * S;
                    } else {
                        int cL = id(i - 1, j, k), cR = id(i, j, k);
                        double un = 0.5 * (ur[cL] + ur[cR]);
                        double lam = std::abs(un) + std::sqrt(un * un + betaAC);
                        Fp = 0.5 * betaAC * (ur[cL] + ur[cR]) - 0.5 * lam * (p[cR] - p[cL]);
                        Fr = 0.5 * (ur[cL]*ur[cL] + ur[cR]*ur[cR] + p[cL] + p[cR]) - 0.5 * lam * (ur[cR] - ur[cL]) - nuEffConst * (ur[cR] - ur[cL]) / dr;
                        Ft = 0.5 * (ut[cL]*ur[cL] + ut[cR]*ur[cR]) - 0.5 * lam * (ut[cR] - ut[cL]) - nuEffConst * (ut[cR] - ut[cL]) / dr;
                        Fx = 0.5 * (ux[cL]*ur[cL] + ux[cR]*ur[cR]) - 0.5 * lam * (ux[cR] - ux[cL]) - nuEffConst * (ux[cR] - ux[cL]) / dr;
                        Rp[cL] -= Fp*S; Rr[cL] -= Fr*S; Rt[cL] -= Ft*S; Rx[cL] -= Fx*S;
                        Rp[cR] += Fp*S; Rr[cR] += Fr*S; Rt[cR] += Ft*S; Rx[cR] += Fx*S;
                    }
                }
            }
        }

        // 2. Azimuthal j-faces (periodic 360°!)
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NR; ++i) {
            double dsT = rC[i] * dth;
            double S   = dr * dx;
            for (int k = 0; k < NX; ++k) {
                for (int j = 0; j < NT; ++j) {
                    int cL = id(i, j, k), cR = id(i, j + 1, k);
                    double un = 0.5 * (ut[cL] + ut[cR]);
                    double lam = std::abs(un) + std::sqrt(un * un + betaAC);
                    double Fp = 0.5 * betaAC * (ut[cL] + ut[cR]) - 0.5 * lam * (p[cR] - p[cL]);
                    double Fr = 0.5 * (ur[cL]*ut[cL] + ur[cR]*ut[cR]) - 0.5 * lam * (ur[cR] - ur[cL]) - nuEffConst * (ur[cR] - ur[cL]) / dsT;
                    double Ft = 0.5 * (ut[cL]*ut[cL] + ut[cR]*ut[cR] + p[cL] + p[cR]) - 0.5 * lam * (ut[cR] - ut[cL]) - nuEffConst * (ut[cR] - ut[cL]) / dsT;
                    double Fx = 0.5 * (ux[cL]*ut[cL] + ux[cR]*ut[cR]) - 0.5 * lam * (ux[cR] - ux[cL]) - nuEffConst * (ux[cR] - ux[cL]) / dsT;
                    Rp[cL] -= Fp*S; Rr[cL] -= Fr*S; Rt[cL] -= Ft*S; Rx[cL] -= Fx*S;
                    Rp[cR] += Fp*S; Rr[cR] += Fr*S; Rt[cR] += Ft*S; Rx[cR] += Fx*S;
                }
            }
        }

        // 3. Axial k-faces (k=0 Block 15b_v7 face w/ single Ø1.0 mm Fuel jet @ 0°; k=NX Plenum floor w/ 12 orifices!)
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NR; ++i) {
            double S = rC[i] * dr * dth;
            for (int j = 0; j < NT; ++j) {
                for (int k = 0; k <= NX; ++k) {
                    if (k == 0) {
                        int cR = id(i, j, 0);
                        double uIn = uJetPeak * inWeight[i * NT + j];
                        double Fp = betaAC * uIn;
                        double Fr = -nuEffConst * (ur[cR] / (0.5 * dx));
                        double Ft = -nuEffConst * (ut[cR] / (0.5 * dx));
                        double Fx = uIn * uIn + p[cR] - nuEffConst * ((ux[cR] - uIn) / (0.5 * dx));
                        Rp[cR] += Fp*S; Rr[cR] += Fr*S; Rt[cR] += Ft*S; Rx[cR] += Fx*S;
                    } else if (k == NX) {
                        int cL = id(i, j, NX - 1);
                        int oid = cellOrifId[i * NT + j];
                        double uOut = 0.0;
                        if (oid >= 0) {
                            // Local stagnation pressure driving the orifice: p_tot = p_static + 0.5 * |u|^2!
                            // This captures dynamic head amplification when the incoming 18 m/s jet hits an orifice directly!
                            double pTotKin = std::max(0.0, p[cL] + 0.5 * (ux[cL]*std::max(ux[cL], 0.0) + 0.25*(ur[cL]*ur[cL] + ut[cL]*ut[cL])));
                            double vOrif = Cd_orif * std::sqrt(2.0 * pTotKin);
                            double dA_orif = orifs[oid].area_m2 * (cellOrifW[i * NT + j] / std::max(orifWSum[oid], 1e-12));
                            uOut = vOrif * (dA_orif / S);
                        }
                        double Fp = betaAC * uOut;
                        double Fr = (oid >= 0) ? (ur[cL] * uOut) : (nuEffConst * (ur[cL] / (0.5 * dx)));
                        double Ft = (oid >= 0) ? (ut[cL] * uOut) : (nuEffConst * (ut[cL] / (0.5 * dx)));
                        double Fx = uOut * uOut + p[cL] + nuEffConst * ((ux[cL] - uOut) / (0.5 * dx));
                        Rp[cL] -= Fp*S; Rr[cL] -= Fr*S; Rt[cL] -= Ft*S; Rx[cL] -= Fx*S;
                    } else {
                        int cL = id(i, j, k - 1), cR = id(i, j, k);
                        double un = 0.5 * (ux[cL] + ux[cR]);
                        double lam = std::abs(un) + std::sqrt(un * un + betaAC);
                        double Fp = 0.5 * betaAC * (ux[cL] + ux[cR]) - 0.5 * lam * (p[cR] - p[cL]);
                        double Fr = 0.5 * (ur[cL]*ux[cL] + ur[cR]*ux[cR]) - 0.5 * lam * (ur[cR] - ur[cL]) - nuEffConst * (ur[cR] - ur[cL]) / dx;
                        double Ft = 0.5 * (ut[cL]*ux[cL] + ut[cR]*ux[cR]) - 0.5 * lam * (ut[cR] - ut[cL]) - nuEffConst * (ut[cR] - ut[cL]) / dx;
                        double Fx = 0.5 * (ux[cL]*ux[cL] + ux[cR]*ux[cR] + p[cL] + p[cR]) - 0.5 * lam * (ux[cR] - ux[cL]) - nuEffConst * (ux[cR] - ux[cL]) / dx;
                        Rp[cL] -= Fp*S; Rr[cL] -= Fr*S; Rt[cL] -= Ft*S; Rx[cL] -= Fx*S;
                        Rp[cR] += Fp*S; Rr[cR] += Fr*S; Rt[cR] += Ft*S; Rx[cR] += Fx*S;
                    }
                }
            }
        }

        // 4. Cylindrical geometric source terms + explicit time step update
        double sumSq = 0.0;
        #pragma omp parallel for reduction(+:sumSq) schedule(static)
        for (int i = 0; i < NR; ++i) {
            double dsT = rC[i] * dth;
            double lamStep = cWaveMax * (1.0/dr + 1.0/dsT + 1.0/dx) + 4.0*nuEffConst*(1.0/(dr*dr) + 1.0/(dsT*dsT) + 1.0/(dx*dx));
            double dt = 0.36 / lamStep;
            for (int j = 0; j < NT; ++j) {
                for (int k = 0; k < NX; ++k) {
                    int c = id(i, j, k);
                    double vCell = vol[c];
                    // Cylindrical source terms: +(p + ut^2)/r in radial eq, -(ur*ut)/r in theta eq
                    Rr[c] += ((p[c] + ut[c]*ut[c]) / rC[i]) * vCell;
                    Rt[c] -= ((ur[c]*ut[c]) / rC[i]) * vCell;
                    double dur = (dt / vCell) * Rr[c];
                    double dut = (dt / vCell) * Rt[c];
                    double dux = (dt / vCell) * Rx[c];
                    double dp  = (dt / vCell) * Rp[c];
                    ur[c] += dur; ut[c] += dut; ux[c] += dux; p[c] += dp;
                    sumSq += dur*dur + dut*dut + dux*dux;
                }
            }
        }

        if (it == 1 || it % 1000 == 0 || it == MAX_IT) {
            double rms = std::sqrt(sumSq / NCELL);
            if (res0 < 0.0) res0 = std::max(rms, 1e-12);
            lastRes = rms / res0;
            if (it % 2500 == 0 || it == MAX_IT)
                std::printf("[CFD3D-Plenum %s] iter=%4d | L2_rel=%.3e\n", tag.c_str(), it, lastRes);
        }
    }

    // Compute exact per-orifice mass flows & statistics!
    double mOutTot = 0.0, mFilmTot = 0.0;
    for (int i = 0; i < NR; ++i) {
        double S = rC[i] * dr * dth;
        for (int j = 0; j < NT; ++j) {
            int oid = cellOrifId[i * NT + j];
            if (oid >= 0) {
                int cL = id(i, j, NX - 1);
                double pTotKin = std::max(0.0, p[cL] + 0.5 * (ux[cL]*std::max(ux[cL], 0.0) + 0.25*(ur[cL]*ur[cL] + ut[cL]*ut[cL])));
                double vOrif = Cd_orif * std::sqrt(2.0 * pTotKin);
                double dA = orifs[oid].area_m2 * (cellOrifW[i * NT + j] / std::max(orifWSum[oid], 1e-12));
                double dm = rho * vOrif * dA;
                orifs[oid].mdot_gps += dm * 1e3;
                orifs[oid].p_up_bar += ((Pc_ref + rho * pTotKin) * 1e-5) * (cellOrifW[i * NT + j] / std::max(orifWSum[oid], 1e-12));
                mOutTot += dm;
                if (orifs[oid].isFilm) mFilmTot += dm;
            }
        }
    }
    for (auto& o : orifs) o.v_exit_ms = (o.mdot_gps * 1e-3) / (rho * o.area_m2);

    auto stats = [&](bool film) {
        std::vector<double> vals;
        for (const auto& o : orifs) if (o.isFilm == film) vals.push_back(o.mdot_gps);
        double mn = *std::min_element(vals.begin(), vals.end());
        double mx = *std::max_element(vals.begin(), vals.end());
        double mean = 0.0; for (double v : vals) mean += v; mean /= vals.size();
        double var = 0.0; for (double v : vals) var += (v - mean)*(v - mean);
        double stdPct = 100.0 * std::sqrt(var / vals.size()) / std::max(mean, 1e-9);
        return std::make_pair(mx / std::max(mn, 1e-9), stdPct);
    };
    auto [fRatio, fStd]   = stats(false);
    auto [flRatio, flStd] = stats(true);

    // Export mid-plane (k = NX/2) and floor (k = NX-1) CSVs for high-res plotting
    {
        std::ofstream f(outDir + "/plenum_midplane_" + tag + ".csv");
        f << "i,j,r_mm,th_deg,y_mm,z_mm,ur_ms,ut_ms,ux_ms,vmag_ms,dp_mbar\n" << std::fixed << std::setprecision(5);
        int km = NX / 2;
        for (int i = 0; i < NR; ++i)
            for (int j = 0; j < NT; ++j) {
                int c = id(i, j, km);
                double y = rC[i]*std::cos(thC[j])*1e3, z = rC[i]*std::sin(thC[j])*1e3;
                double vm = std::sqrt(ur[c]*ur[c] + ut[c]*ut[c] + ux[c]*ux[c]);
                f << i << "," << j << "," << rC[i]*1e3 << "," << thC[j]*180.0/PI << "," << y << "," << z << ","
                  << ur[c] << "," << ut[c] << "," << ux[c] << "," << vm << "," << (rho * p[c] * 1e-2) << "\n";
            }
    }
    {
        std::ofstream f(outDir + "/plenum_floor_" + tag + ".csv");
        f << "i,j,r_mm,th_deg,y_mm,z_mm,dp_tot_mbar,vmag_ms\n" << std::fixed << std::setprecision(5);
        for (int i = 0; i < NR; ++i)
            for (int j = 0; j < NT; ++j) {
                int c = id(i, j, NX - 1);
                double y = rC[i]*std::cos(thC[j])*1e3, z = rC[i]*std::sin(thC[j])*1e3;
                double pTotKin = std::max(0.0, p[c] + 0.5 * (ux[c]*std::max(ux[c], 0.0) + 0.25*(ur[c]*ur[c] + ut[c]*ut[c])));
                double vm = std::sqrt(ur[c]*ur[c] + ut[c]*ut[c] + ux[c]*ux[c]);
                f << i << "," << j << "," << rC[i]*1e3 << "," << thC[j]*180.0/PI << "," << y << "," << z << ","
                  << (rho * pTotKin * 1e-2) << "," << vm << "\n";
            }
    }
    {
        std::ofstream f(outDir + "/plenum_orifices_" + tag + ".csv");
        f << "name,is_film,r_mm,th_deg,dia_mm,mdot_gps,v_exit_ms,p_up_bar\n" << std::fixed << std::setprecision(5);
        for (const auto& o : orifs)
            f << o.name << "," << (o.isFilm ? 1 : 0) << "," << o.r_mm << "," << o.th_deg << "," << o.dia_mm << ","
              << o.mdot_gps << "," << o.v_exit_ms << "," << o.p_up_bar << "\n";
    }

    // Export 3D ParaView Legacy VTK Structured Grid (.vtk) for interactive 3D inspection!
    if (writeVtk) {
        std::ofstream vf(outDir + "/cfd3d_plenum_" + tag + ".vtk");
        vf << "# vtk DataFile Version 3.0\n3D Annular Fuel+Film Plenum CFD (liquid_motor_l1)\nASCII\nDATASET STRUCTURED_GRID\n";
        vf << "DIMENSIONS " << NX << " " << (NT + 1) << " " << NR << "\n";
        int nPts = NX * (NT + 1) * NR;
        vf << "POINTS " << nPts << " float\n" << std::fixed << std::setprecision(4);
        for (int i = 0; i < NR; ++i)
            for (int j = 0; j <= NT; ++j) {
                double th = (j % NT + 0.5) * dth;
                double y = rC[i] * std::cos(th) * 1e3, z = rC[i] * std::sin(th) * 1e3;
                for (int k = 0; k < NX; ++k) vf << xC[k]*1e3 << " " << y << " " << z << "\n";
            }
        vf << "POINT_DATA " << nPts << "\n";
        vf << "SCALARS dp_mbar float 1\nLOOKUP_TABLE default\n";
        for (int i = 0; i < NR; ++i)
            for (int j = 0; j <= NT; ++j)
                for (int k = 0; k < NX; ++k) vf << (rho * p[id(i, j % NT, k)] * 1e-2) << "\n";
        vf << "VECTORS velocity_ms float\n";
        for (int i = 0; i < NR; ++i)
            for (int j = 0; j <= NT; ++j) {
                int jp = j % NT; double cT = std::cos(thC[jp]), sT = std::sin(thC[jp]);
                for (int k = 0; k < NX; ++k) {
                    int c = id(i, jp, k);
                    double vy = ur[c]*cT - ut[c]*sT, vz = ur[c]*sT + ut[c]*cT;
                    vf << ux[c] << " " << vy << " " << vz << "\n";
                }
            }
    }

    double pMean = 0.0;
    for (int c = 0; c < NCELL; ++c) pMean += p[c];
    pMean = (pMean / NCELL) * rho * 1e-5;

    return {phaseDeg, pMean, mdotTarget * 1e3, mOutTot * 1e3, 100.0 * mFilmTot / std::max(mOutTot, 1e-9), fRatio, flRatio, fStd, flStd, lastRes, orifs};
}

int main(int argc, char** argv) {
    std::string dir = (argc > 1) ? argv[1] : ".";
    std::cout << "=== CFD 3D-A: Annular Fuel+Film Plenum (Phase 0.0° — Direct Jet Impact) ===\n";
    auto r0  = runPlenum3D(dir, "phase_0deg",   0.0,  false);
    std::cout << "\n=== CFD 3D-A: Annular Fuel+Film Plenum (Phase +22.5° — Solid Floor Impact) ===\n";
    auto r22 = runPlenum3D(dir, "phase_22d5deg", 22.5, true);

    std::ofstream jf(dir + "/cfd3d_plenum_summary.json");
    jf << std::fixed << std::setprecision(4)
       << "{\n"
       << "  \"phase_0deg\": { \"mdot_in_gps\": " << r0.mdot_in_gps << ", \"mdot_out_gps\": " << r0.mdot_out_gps
       << ", \"film_share_pct\": " << r0.film_share_pct << ", \"fuel_max_min\": " << r0.fuel_max_min_ratio
       << ", \"film_max_min\": " << r0.film_max_min_ratio << ", \"fuel_std_pct\": " << r0.fuel_std_pct
       << ", \"film_std_pct\": " << r0.film_std_pct << ", \"dp_plenum_mbar\": " << r0.dp_inlet_to_plenum_bar * 1e3 << " },\n"
       << "  \"phase_22d5deg\": { \"mdot_in_gps\": " << r22.mdot_in_gps << ", \"mdot_out_gps\": " << r22.mdot_out_gps
       << ", \"film_share_pct\": " << r22.film_share_pct << ", \"fuel_max_min\": " << r22.fuel_max_min_ratio
       << ", \"film_max_min\": " << r22.film_max_min_ratio << ", \"fuel_std_pct\": " << r22.fuel_std_pct
       << ", \"film_std_pct\": " << r22.film_std_pct << ", \"dp_plenum_mbar\": " << r22.dp_inlet_to_plenum_bar * 1e3 << " }\n"
       << "}\n";

    std::printf("\n================================================================================\n");
    std::printf(" CFD 3D-A SUMMARY — 3D ANNULAR PLENUM FLOW (1x Ø1.0mm Inlet @ 0° -> 12 Orifices)\n");
    std::printf("================================================================================\n");
    std::printf(" Phase  0.0°: m_out=%.2f g/s (film=%.1f%%) | Fuel max/min=%.3f (std=%.1f%%) | Film max/min=%.3f (std=%.1f%%)\n",
                r0.mdot_out_gps, r0.film_share_pct, r0.fuel_max_min_ratio, r0.fuel_std_pct, r0.film_max_min_ratio, r0.film_std_pct);
    std::printf(" Phase 22.5°: m_out=%.2f g/s (film=%.1f%%) | Fuel max/min=%.3f (std=%.1f%%) | Film max/min=%.3f (std=%.1f%%)\n",
                r22.mdot_out_gps, r22.film_share_pct, r22.fuel_max_min_ratio, r22.fuel_std_pct, r22.film_max_min_ratio, r22.film_std_pct);
    std::printf("================================================================================\n");
    return 0;
}
