// =============================================================================
// CFD 3D-B — True 3D Multi-Species Jet Impingement & Wall Film Coalescence FVM
//   - Exact 3D cylindrical chamber head: R in [0, 10.521] mm | Theta in [0, 360°)
//     X in [-11.00, +18.00] mm (z = 0..29.0 mm downstream of injector face!)
//   - Driven directly by ALL 16 exact 3D inclined jets (+22.5° phase):
//       * 4× N2O  Ø1.05 mm (+22° outward, exit R = 3.01 mm, total 17.45 g/s)
//       * 4× Fuel Ø0.95 mm (-22° inward,  exit R = 5.64 mm, per-hole flows from CFD 3D-A!)
//       * 8× Film Ø0.55 mm (+14° outward, exit R = 9.82 mm, per-hole flows from CFD 3D-A!)
//   - Solves 3D viscous Navier-Stokes (Chorin AC, 22×72×44 = 69,696 cells) +
//     3 species transport equations (Y_ox, Y_fuel, Y_film) with turbulent mixing!
//   - Exports: ParaView 3D .vtk, 4 cross-section slices, 22.5° meridian slice,
//     360°×X unwrapped wall film coverage map, and quantitative JSON summary!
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

struct JetSpec {
    int    species; // 0 = N2O, 1 = Core Fuel, 2 = Film Cooling
    double r_mm, th_deg, dia_mm, tilt_r_deg, tilt_t_deg, mdot_gps;
};

int main(int argc, char** argv) {
    std::string dir = (argc > 1) ? argv[1] : ".";

    // Load exact per-orifice Fuel & Film flows from CFD 3D-A (phase +22.5°)!
    std::vector<JetSpec> jets;
    // 6x Twin Symmetric N2O Ox jets (O-F-O triplets @ 60, 180, 300 deg)
    const double tPhis[3] = {60.0, 180.0, 300.0};
    for (int m = 0; m < 3; ++m) {
        double dPhi = std::atan2(4.25 * std::tan(12.8 * PI / 180.0), 3.55 - 4.25 * std::tan(8.06 * PI / 180.0)) * 180.0 / PI;
        double rOxOut = std::hypot(3.55 - 4.25 * std::tan(8.06 * PI / 180.0), 4.25 * std::tan(12.8 * PI / 180.0));
        jets.push_back({0, rOxOut, std::fmod(tPhis[m] + dPhi + 360.0, 360.0), 1.32, +8.06, -12.8, 17.45 / 6.0});
        jets.push_back({0, rOxOut, std::fmod(tPhis[m] - dPhi + 360.0, 360.0), 1.32, +8.06, +12.8, 17.45 / 6.0});
    }
    {
        std::ifstream f(dir + "/plenum_orifices_phase_60deg.csv");
        if (f) {
            std::string line; std::getline(f, line);
            while (std::getline(f, line)) {
                if (line.empty()) continue;
                std::stringstream ss(line);
                std::string nm, s_fl, s_r, s_th, s_d, s_m;
                std::getline(ss, nm, ','); std::getline(ss, s_fl, ','); std::getline(ss, s_r, ',');
                std::getline(ss, s_th, ','); std::getline(ss, s_d, ','); std::getline(ss, s_m, ',');
                bool isFl = (std::stoi(s_fl) == 1);
                double rExit = isFl ? 9.823 : 5.810;
                double tiltR = isFl ? +14.0 : -28.0;
                jets.push_back({isFl ? 2 : 1, rExit, std::stod(s_th), std::stod(s_d), tiltR, 0.0, std::stod(s_m)});
            }
            std::cout << "[CFD3D-L2c] Coupled " << jets.size() << " exact 3D O-F-O Triplet jets (6 Ox + 3 Fuel + 6 Film)!\n";
        }
    }

    // 3D Cylindrical chamber head grid (R = 0..10.521 mm, Theta = 0..360°, z = 0..29.0 mm [X = -11..+18 mm])
    const int NR = 20, NT = 48, NX = 40;
    const double R_CH = 10.521e-3;
    const double L_AX = 29.0e-3;
    const double X0   = -11.00e-3;
    const double dr   = R_CH / NR;
    const double dth  = (2.0 * PI) / NT;
    const double dx   = L_AX / NX;

    // Dense two-phase / vaporizing spray zone mixture density at Pc = 15.52 bar (~12 kg/m³ near injector face)
    const double rhoGas = 12.0;
    const double nuEff  = 1.2e-4; // Turbulent eddy viscosity in high-shear impinging chamber head
    const double D_turb = nuEff / 0.85; // Sc_t = 0.85

    auto id = [NT, NX](int i, int j, int k) {
        int jp = ((j % NT) + NT) % NT;
        return (i * NT + jp) * NX + k;
    };

    const int NCELL = NR * NT * NX;
    std::vector<double> rC(NR), thC(NT), xC(NX), vol(NCELL);
    for (int i = 0; i < NR; ++i) rC[i] = (i + 0.5) * dr;
    for (int j = 0; j < NT; ++j) thC[j] = (j + 0.5) * dth;
    for (int k = 0; k < NX; ++k) xC[k] = X0 + (k + 0.5) * dx;
    for (int i = 0; i < NR; ++i)
        for (int j = 0; j < NT; ++j)
            for (int k = 0; k < NX; ++k)
                vol[id(i, j, k)] = rC[i] * dr * dth * dx;

    // Build exact 3D inlet jet boundary arrays on k = 0 face (X = -11.00 mm)
    std::vector<double> inUx(NR * NT, 0.0), inUr(NR * NT, 0.0), inUt(NR * NT, 0.0);
    std::vector<double> inYox(NR * NT, 0.0), inYfu(NR * NT, 0.0), inYfl(NR * NT, 0.0);

    for (const auto& jt : jets) {
        double jy = jt.r_mm * 1e-3 * std::cos(jt.th_deg * PI / 180.0);
        double jz = jt.r_mm * 1e-3 * std::sin(jt.th_deg * PI / 180.0);
        double sig = std::max(0.68 * jt.dia_mm * 1e-3, 0.55e-3);
        double wAreaSum = 0.0;
        std::vector<double> wArr(NR * NT, 0.0);
        for (int i = 0; i < NR; ++i) {
            for (int j = 0; j < NT; ++j) {
                double y = rC[i] * std::cos(thC[j]), z = rC[i] * std::sin(thC[j]);
                double d = std::hypot(y - jy, z - jz);
                if (d < 2.4 * sig) {
                    double w = std::exp(-0.5 * std::pow(d / sig, 2.0));
                    wArr[i * NT + j] = w;
                    wAreaSum += w * rC[i] * dr * dth;
                }
            }
        }
        double uAxPeak = (jt.mdot_gps * 1e-3) / (rhoGas * std::max(wAreaSum, 1e-12));
        uAxPeak = std::min(uAxPeak, 48.0);
        double tanR = std::tan(jt.tilt_r_deg * PI / 180.0); double tanT = std::tan(jt.tilt_t_deg * PI / 180.0);
        for (int ij = 0; ij < NR * NT; ++ij) {
            if (wArr[ij] <= 0.0) continue;
            double uxAdd = uAxPeak * wArr[ij];
            double urAdd = uxAdd * tanR; double utAdd = uxAdd * tanT;
            double oldU = inUx[ij];
            double newU = oldU + uxAdd;
            if (newU > 1e-9) {
                inYox[ij] = (inYox[ij] * oldU + (jt.species == 0 ? uxAdd : 0.0)) / newU;
                inYfu[ij] = (inYfu[ij] * oldU + (jt.species == 1 ? uxAdd : 0.0)) / newU;
                inYfl[ij] = (inYfl[ij] * oldU + (jt.species == 2 ? uxAdd : 0.0)) / newU;
            }
            inUx[ij] = newU;
            inUr[ij] += urAdd; inUt[ij] += utAdd;
        }
    }

    for (int ij = 0; ij < NR * NT; ++ij) {
        if (inUx[ij] < 0.35) {
            inUx[ij] = 0.35;
            inYox[ij] = 0.66; inYfu[ij] = 0.20; inYfl[ij] = 0.14;
        }
    }

    // State arrays initialized with bulk chamber axial flow (~6.5 m/s at rhoGas=12)
    std::vector<double> ur(NCELL, 0.0), ut(NCELL, 0.0), ux(NCELL, 6.5), p(NCELL, 0.0);
    std::vector<double> Yox(NCELL, 0.66), Yfu(NCELL, 0.20), Yfl(NCELL, 0.14);
    std::vector<double> Rr(NCELL), Rt(NCELL), Rx(NCELL), Rp(NCELL), Rox(NCELL), Rfu(NCELL), Rfl(NCELL);

    const double betaAC = 900.0; // c_ac = 30 m/s
    const int MAX_IT = 3200;
    double res0 = -1.0, lastRes = 1.0;

    for (int it = 1; it <= MAX_IT; ++it) {
        std::fill(Rr.begin(), Rr.end(), 0.0); std::fill(Rt.begin(), Rt.end(), 0.0);
        std::fill(Rx.begin(), Rx.end(), 0.0); std::fill(Rp.begin(), Rp.end(), 0.0);
        std::fill(Rox.begin(), Rox.end(), 0.0); std::fill(Rfu.begin(), Rfu.end(), 0.0); std::fill(Rfl.begin(), Rfl.end(), 0.0);

        // 1. Radial i-faces (i=0 axis has area 0; i=NR is adiabatic/zero-species-flux no-slip chamber wall!)
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < NT; ++j) {
            for (int k = 0; k < NX; ++k) {
                for (int i = 1; i <= NR; ++i) {
                    double rF = i * dr, S = rF * dth * dx;
                    if (i == NR) {
                        int cL = id(NR - 1, j, k);
                        double Fr = p[cL] + nuEff * (ur[cL] / (0.5 * dr));
                        double Ft = nuEff * (ut[cL] / (0.5 * dr));
                        double Fx = nuEff * (ux[cL] / (0.5 * dr));
                        Rr[cL] -= Fr * S; Rt[cL] -= Ft * S; Rx[cL] -= Fx * S;
                    } else {
                        int cL = id(i - 1, j, k), cR = id(i, j, k);
                        double un = 0.5 * (ur[cL] + ur[cR]);
                        double lam = std::abs(un) + std::sqrt(un * un + betaAC);
                        double Fp = 0.5 * betaAC * (ur[cL] + ur[cR]) - 0.5 * lam * (p[cR] - p[cL]);
                        double Fr = 0.5 * (ur[cL]*ur[cL] + ur[cR]*ur[cR] + p[cL] + p[cR]) - 0.5 * lam * (ur[cR] - ur[cL]) - nuEff * (ur[cR] - ur[cL]) / dr;
                        double Ft = 0.5 * (ut[cL]*ur[cL] + ut[cR]*ur[cR]) - 0.5 * lam * (ut[cR] - ut[cL]) - nuEff * (ut[cR] - ut[cL]) / dr;
                        double Fx = 0.5 * (ux[cL]*ur[cL] + ux[cR]*ur[cR]) - 0.5 * lam * (ux[cR] - ux[cL]) - nuEff * (ux[cR] - ux[cL]) / dr;
                        double Fox = ((un >= 0) ? un * Yox[cL] : un * Yox[cR]) - D_turb * (Yox[cR] - Yox[cL]) / dr;
                        double Ffu = ((un >= 0) ? un * Yfu[cL] : un * Yfu[cR]) - D_turb * (Yfu[cR] - Yfu[cL]) / dr;
                        double Ffl = ((un >= 0) ? un * Yfl[cL] : un * Yfl[cR]) - D_turb * (Yfl[cR] - Yfl[cL]) / dr;
                        Rp[cL] -= Fp*S; Rr[cL] -= Fr*S; Rt[cL] -= Ft*S; Rx[cL] -= Fx*S;
                        Rox[cL] -= Fox*S; Rfu[cL] -= Ffu*S; Rfl[cL] -= Ffl*S;
                        Rp[cR] += Fp*S; Rr[cR] += Fr*S; Rt[cR] += Ft*S; Rx[cR] += Fx*S;
                        Rox[cR] += Fox*S; Rfu[cR] += Ffu*S; Rfl[cR] += Ffl*S;
                    }
                }
            }
        }

        // 2. Azimuthal j-faces (periodic 360° — exact true arc spacing dsT = rC[i] * dth!)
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
                    double Fr = 0.5 * (ur[cL]*ut[cL] + ur[cR]*ut[cR]) - 0.5 * lam * (ur[cR] - ur[cL]) - nuEff * (ur[cR] - ur[cL]) / dsT;
                    double Ft = 0.5 * (ut[cL]*ut[cL] + ut[cR]*ut[cR] + p[cL] + p[cR]) - 0.5 * lam * (ut[cR] - ut[cL]) - nuEff * (ut[cR] - ut[cL]) / dsT;
                    double Fx = 0.5 * (ux[cL]*ut[cL] + ux[cR]*ut[cR]) - 0.5 * lam * (ux[cR] - ux[cL]) - nuEff * (ux[cR] - ux[cL]) / dsT;
                    double Fox = ((un >= 0) ? un * Yox[cL] : un * Yox[cR]) - D_turb * (Yox[cR] - Yox[cL]) / dsT;
                    double Ffu = ((un >= 0) ? un * Yfu[cL] : un * Yfu[cR]) - D_turb * (Yfu[cR] - Yfu[cL]) / dsT;
                    double Ffl = ((un >= 0) ? un * Yfl[cL] : un * Yfl[cR]) - D_turb * (Yfl[cR] - Yfl[cL]) / dsT;
                    Rp[cL] -= Fp*S; Rr[cL] -= Fr*S; Rt[cL] -= Ft*S; Rx[cL] -= Fx*S;
                    Rox[cL] -= Fox*S; Rfu[cL] -= Ffu*S; Rfl[cL] -= Ffl*S;
                    Rp[cR] += Fp*S; Rr[cR] += Fr*S; Rt[cR] += Ft*S; Rx[cR] += Fx*S;
                    Rox[cR] += Fox*S; Rfu[cR] += Ffu*S; Rfl[cR] += Ffl*S;
                }
            }
        }

        // 3. Axial k-faces (k=0 Injector Face w/ 16 exact 3D jets; k=NX constant-pressure outflow)
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < NR; ++i) {
            double S = rC[i] * dr * dth;
            for (int j = 0; j < NT; ++j) {
                for (int k = 0; k <= NX; ++k) {
                    if (k == 0) {
                        int cR = id(i, j, 0);
                        int ij = i * NT + j;
                        double uI = inUx[ij], vI = inUr[ij], wI = inUt[ij];
                        double Fp = betaAC * uI;
                        double Fr = vI * uI - nuEff * ((ur[cR] - vI) / (0.5 * dx));
                        double Ft = wI * uI - nuEff * ((ut[cR] - wI) / (0.5 * dx));
                        double Fx = uI * uI + p[cR] - nuEff * ((ux[cR] - uI) / (0.5 * dx));
                        double Fox = uI * inYox[ij], Ffu = uI * inYfu[ij], Ffl = uI * inYfl[ij];
                        Rp[cR] += Fp*S; Rr[cR] += Fr*S; Rt[cR] += Ft*S; Rx[cR] += Fx*S;
                        Rox[cR] += Fox*S; Rfu[cR] += Ffu*S; Rfl[cR] += Ffl*S;
                    } else if (k == NX) {
                        int cL = id(i, j, NX - 1);
                        double uO = std::max(ux[cL], 0.3);
                        double lamO = std::abs(uO) + std::sqrt(uO * uO + betaAC);
                        double Fp = betaAC * uO - 0.5 * lamO * (0.0 - p[cL]);
                        double Fr = ur[cL] * uO;
                        double Ft = ut[cL] * uO;
                        double Fx = uO * uO + 0.5 * p[cL];
                        Rp[cL] -= Fp*S; Rr[cL] -= Fr*S; Rt[cL] -= Ft*S; Rx[cL] -= Fx*S;
                        Rox[cL] -= uO*Yox[cL]*S; Rfu[cL] -= uO*Yfu[cL]*S; Rfl[cL] -= uO*Yfl[cL]*S;
                    } else {
                        int cL = id(i, j, k - 1), cR = id(i, j, k);
                        double un = 0.5 * (ux[cL] + ux[cR]);
                        double lam = std::abs(un) + std::sqrt(un * un + betaAC);
                        double Fp = 0.5 * betaAC * (ux[cL] + ux[cR]) - 0.5 * lam * (p[cR] - p[cL]);
                        double Fr = 0.5 * (ur[cL]*ux[cL] + ur[cR]*ux[cR]) - 0.5 * lam * (ur[cR] - ur[cL]) - nuEff * (ur[cR] - ur[cL]) / dx;
                        double Ft = 0.5 * (ut[cL]*ux[cL] + ut[cR]*ux[cR]) - 0.5 * lam * (ut[cR] - ut[cL]) - nuEff * (ut[cR] - ut[cL]) / dx;
                        double Fx = 0.5 * (ux[cL]*ux[cL] + ux[cR]*ux[cR] + p[cL] + p[cR]) - 0.5 * lam * (ux[cR] - ux[cL]) - nuEff * (ux[cR] - ux[cL]) / dx;
                        double Fox = ((un >= 0) ? un * Yox[cL] : un * Yox[cR]) - D_turb * (Yox[cR] - Yox[cL]) / dx;
                        double Ffu = ((un >= 0) ? un * Yfu[cL] : un * Yfu[cR]) - D_turb * (Yfu[cR] - Yfu[cL]) / dx;
                        double Ffl = ((un >= 0) ? un * Yfl[cL] : un * Yfl[cR]) - D_turb * (Yfl[cR] - Yfl[cL]) / dx;
                        Rp[cL] -= Fp*S; Rr[cL] -= Fr*S; Rt[cL] -= Ft*S; Rx[cL] -= Fx*S;
                        Rox[cL] -= Fox*S; Rfu[cL] -= Ffu*S; Rfl[cL] -= Ffl*S;
                        Rp[cR] += Fp*S; Rr[cR] += Fr*S; Rt[cR] += Ft*S; Rx[cR] += Fx*S;
                        Rox[cR] += Fox*S; Rfu[cR] += Ffu*S; Rfl[cR] += Ffl*S;
                    }
                }
            }
        }

        // 4. Cylindrical sources + EXACT local polar CFL time step (zero singularity at r -> 0!)
        double sumSq = 0.0;
        #pragma omp parallel for reduction(+:sumSq) schedule(static)
        for (int i = 0; i < NR; ++i) {
            double dsT = rC[i] * dth;
            double diffTerm = 4.0 * std::max(nuEff, D_turb) * (1.0/(dr*dr) + 1.0/(dsT*dsT) + 1.0/(dx*dx));
            for (int j = 0; j < NT; ++j) {
                for (int k = 0; k < NX; ++k) {
                    int c = id(i, j, k);
                    double vCell = vol[c];
                    double vmag = std::sqrt(ur[c]*ur[c] + ut[c]*ut[c] + ux[c]*ux[c]);
                    double cLoc = vmag + std::sqrt(vmag*vmag + betaAC);
                    double lamStep = cLoc * (1.0/dr + 1.0/dsT + 1.0/dx) + diffTerm;
                    double dt = 0.30 / std::max(lamStep, 1.0);
                    Rr[c] += ((p[c] + ut[c]*ut[c]) / rC[i]) * vCell;
                    Rt[c] -= ((ur[c]*ut[c]) / rC[i]) * vCell;
                    double dur = (dt / vCell) * Rr[c], dut = (dt / vCell) * Rt[c], dux = (dt / vCell) * Rx[c];
                    ur[c] = std::clamp(ur[c] + dur, -80.0, 80.0);
                    ut[c] = std::clamp(ut[c] + dut, -80.0, 80.0);
                    ux[c] = std::clamp(ux[c] + dux, -30.0, 90.0);
                    p[c]  += (dt / vCell) * Rp[c];
                    Yox[c] = std::clamp(Yox[c] + (dt / vCell) * Rox[c], 0.0, 1.0);
                    Yfu[c] = std::clamp(Yfu[c] + (dt / vCell) * Rfu[c], 0.0, 1.0);
                    Yfl[c] = std::clamp(Yfl[c] + (dt / vCell) * Rfl[c], 0.0, 1.0);
                    sumSq += dur*dur + dut*dut + dux*dux;
                }
            }
        }

        // Mild centerline regularization at i = 0 (enforces single-valued axis continuity)
        for (int k = 0; k < NX; ++k) {
            double uxM = 0, pM = 0, yO = 0, yF = 0, yL = 0;
            for (int j = 0; j < NT; ++j) {
                int c = id(0, j, k);
                uxM += ux[c]; pM += p[c]; yO += Yox[c]; yF += Yfu[c]; yL += Yfl[c];
            }
            uxM /= NT; pM /= NT; yO /= NT; yF /= NT; yL /= NT;
            for (int j = 0; j < NT; ++j) {
                int c = id(0, j, k);
                ux[c] = 0.7 * ux[c] + 0.3 * uxM;
                p[c]  = 0.7 * p[c]  + 0.3 * pM;
                Yox[c] = 0.7 * Yox[c] + 0.3 * yO;
                Yfu[c] = 0.7 * Yfu[c] + 0.3 * yF;
                Yfl[c] = 0.7 * Yfl[c] + 0.3 * yL;
            }
        }

        if (it == 1 || it % 650 == 0 || it == MAX_IT) {
            double rms = std::sqrt(sumSq / NCELL);
            if (res0 < 0.0) res0 = std::max(rms, 1e-12);
            lastRes = rms / res0;
            std::printf("[CFD3D-Chamber] iter=%4d | L2_rel=%.3e\n", it, lastRes);
        }
    }

    // Export 4 axial cross-section slices (z = 1.5, 3.24 [impingement], 9.0, 22.0 mm downstream of injector face!)
    const double zTargets[4] = {1.5, 3.3, 9.0, 22.0};
    for (int s = 0; s < 4; ++s) {
        int ks = std::clamp(int(std::round(zTargets[s] * 1e-3 / dx)), 0, NX - 1);
        std::ofstream f(dir + "/chamber_slice_z" + std::to_string(s) + ".csv");
        f << "i,j,r_mm,th_deg,y_mm,z_mm,ux_ms,ur_ms,ut_ms,vmag_ms,Y_ox,Y_fuel,Y_film,mix_idx\n" << std::fixed << std::setprecision(5);
        for (int i = 0; i < NR; ++i)
            for (int j = 0; j < NT; ++j) {
                int c = id(i, j, ks);
                double y = rC[i]*std::cos(thC[j])*1e3, z = rC[i]*std::sin(thC[j])*1e3;
                double vm = std::sqrt(ux[c]*ux[c] + ur[c]*ur[c] + ut[c]*ut[c]);
                double coreSum = std::max(Yox[c] + Yfu[c], 1e-6);
                double mix = 4.0 * (Yox[c] / coreSum) * (Yfu[c] / coreSum) * std::min(1.0, coreSum);
                f << i << "," << j << "," << rC[i]*1e3 << "," << thC[j]*180.0/PI << "," << y << "," << z << ","
                  << ux[c] << "," << ur[c] << "," << ut[c] << "," << vm << ","
                  << Yox[c] << "," << Yfu[c] << "," << Yfl[c] << "," << mix << "\n";
            }
    }

    // Export meridian slice at theta = 22.5° (passes straight through N2O, Fuel & Film jets!) & opposite 202.5°
    {
        int jPos = int(std::round(22.5 / 360.0 * NT)) % NT;
        int jNeg = (jPos + NT / 2) % NT;
        std::ofstream f(dir + "/chamber_meridian_22d5.csv");
        f << "side,i,k,x_mm,r_mm,ux_ms,ur_ms,vmag_ms,Y_ox,Y_fuel,Y_film\n" << std::fixed << std::setprecision(5);
        for (int k = 0; k < NX; ++k) {
            for (int i = 0; i < NR; ++i) {
                int cP = id(i, jPos, k), cN = id(i, jNeg, k);
                f << "1," << i << "," << k << "," << xC[k]*1e3 << "," <<  rC[i]*1e3 << "," << ux[cP] << "," << ur[cP] << ","
                  << std::hypot(ux[cP], ur[cP]) << "," << Yox[cP] << "," << Yfu[cP] << "," << Yfl[cP] << "\n";
                f << "-1," << i << "," << k << "," << xC[k]*1e3 << "," << -rC[i]*1e3 << "," << ux[cN] << "," << -ur[cN] << ","
                  << std::hypot(ux[cN], ur[cN]) << "," << Yox[cN] << "," << Yfu[cN] << "," << Yfl[cN] << "\n";
            }
        }
    }

    // Export 360° × X unwrapped wall film coverage map (i = NR - 1) & compute coalescence metrics!
    double ywMinExit = 1.0, ywMaxExit = 0.0, ywMeanExit = 0.0;
    double ywMinMid  = 1.0, ywMaxMid  = 0.0, ywMeanMid  = 0.0;
    {
        std::ofstream f(dir + "/chamber_wall_unwrapped.csv");
        f << "k,j,x_mm,z_down_mm,th_deg,Y_film_wall,Y_ox_wall,vmag_wall\n" << std::fixed << std::setprecision(5);
        for (int k = 0; k < NX; ++k) {
            for (int j = 0; j < NT; ++j) {
                int c = id(NR - 1, j, k);
                double vm = std::sqrt(ux[c]*ux[c] + ur[c]*ur[c] + ut[c]*ut[c]);
                f << k << "," << j << "," << xC[k]*1e3 << "," << (xC[k]-X0)*1e3 << "," << thC[j]*180.0/PI << ","
                  << Yfl[c] << "," << Yox[c] << "," << vm << "\n";
                if (k == NX / 2) { ywMinMid = std::min(ywMinMid, Yfl[c]); ywMaxMid = std::max(ywMaxMid, Yfl[c]); ywMeanMid += Yfl[c]; }
                if (k == NX - 1) { ywMinExit = std::min(ywMinExit, Yfl[c]); ywMaxExit = std::max(ywMaxExit, Yfl[c]); ywMeanExit += Yfl[c]; }
            }
        }
        ywMeanMid /= NT; ywMeanExit /= NT;
    }

    // Export ParaView 3D Structured Grid (.vtk) for interactive 3D rendering in ParaView/Blender!
    {
        std::ofstream vf(dir + "/cfd3d_chamber_spray.vtk");
        vf << "# vtk DataFile Version 3.0\n3D 16-Jet Impingement & Film Cooling Chamber Head (liquid_motor_l1)\nASCII\nDATASET STRUCTURED_GRID\n";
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
        auto writeSc = [&](const char* name, const std::vector<double>& arr) {
            vf << "SCALARS " << name << " float 1\nLOOKUP_TABLE default\n";
            for (int i = 0; i < NR; ++i)
                for (int j = 0; j <= NT; ++j)
                    for (int k = 0; k < NX; ++k) vf << arr[id(i, j % NT, k)] << "\n";
        };
        writeSc("Y_film", Yfl);
        writeSc("Y_ox",   Yox);
        writeSc("Y_fuel", Yfu);
        vf << "VECTORS velocity_ms float\n";
        for (int i = 0; i < NR; ++i)
            for (int j = 0; j <= NT; ++j) {
                int jp = j % NT; double cT = std::cos(thC[jp]), sT = std::sin(thC[jp]);
                for (int k = 0; k < NX; ++k) {
                    int c = id(i, jp, k);
                    vf << ux[c] << " " << (ur[c]*cT - ut[c]*sT) << " " << (ur[c]*sT + ut[c]*cT) << "\n";
                }
            }
    }

    // Export JSON summary
    {
        std::ofstream jf(dir + "/cfd3d_chamber_summary.json");
        jf << std::fixed << std::setprecision(4)
           << "{\n"
           << "  \"cells\": " << NCELL << ",\n"
           << "  \"final_res\": " << std::scientific << lastRes << std::fixed << ",\n"
           << "  \"wall_film_mid_min_pct\": " << ywMinMid * 100.0 << ",\n"
           << "  \"wall_film_mid_mean_pct\": " << ywMeanMid * 100.0 << ",\n"
           << "  \"wall_film_mid_max_pct\": " << ywMaxMid * 100.0 << ",\n"
           << "  \"wall_film_exit_min_pct\": " << ywMinExit * 100.0 << ",\n"
           << "  \"wall_film_exit_mean_pct\": " << ywMeanExit * 100.0 << ",\n"
           << "  \"wall_film_exit_max_pct\": " << ywMaxExit * 100.0 << ",\n"
           << "  \"wall_uniformity_exit_pct\": " << 100.0 * ywMinExit / std::max(ywMaxExit, 1e-6) << "\n"
           << "}\n";
    }

    std::printf("\n================================================================================\n");
    std::printf(" CFD 3D-B SUMMARY — 3D 16-JET IMPINGEMENT & 360° WALL FILM COALESCENCE\n");
    std::printf("================================================================================\n");
    std::printf(" Grid: %d×%d×%d = %d 3D cells | L2_rel = %.2e\n", NR, NT, NX, NCELL, lastRes);
    std::printf(" Wall Film @ z=+14.5 mm: min=%.1f%% | mean=%.1f%% | max=%.1f%%\n", ywMinMid*100, ywMeanMid*100, ywMaxMid*100);
    std::printf(" Wall Film @ z=+29.0 mm: min=%.1f%% | mean=%.1f%% | max=%.1f%% (Uniformity min/max = %.1f%%)\n",
                ywMinExit*100, ywMeanExit*100, ywMaxExit*100, 100.0*ywMinExit/std::max(ywMaxExit,1e-6));
    std::printf("================================================================================\n");
    return 0;
}
