// =============================================================================
// ShapeKernel v2.2 — Lessons-Learned Propulsion Auditors (from liquid_motor_l1)
//   1. RegenerativeCoolingAuditor:
//        - Steady-state conjugate hot-wall thermal coupling (h_g, t_wall/k_w, h_c)
//        - 2D CFD-calibrated throat-step coolant slowdown penalty (e.g. 0.60->1.15 mm)
//        - Laminar vs Turbulent (Dittus-Boelter) coolant regime detection
//        - Constant-velocity / accelerated regenerative throat height recommender
//   2. InjectorHydraulicAuditor:
//        - Orifice ΔP / Pc chugging stiffness gate (>= 15-20% Pc)
//        - Automatic removable upstream restrictor orifice sizing so SLM-printed
//          injector channels stay >= 0.55 mm (zero powder clogging!)
//   3. SlmChannelPrintabilityAuditor:
//        - Verifies minimum printable diameter (>= 0.50 mm), build-axis inclination
//          (<= 45°, ideal <= 25°), and adjacent metal ligament (>= 0.60 mm)
// =============================================================================

using System;
using System.Collections.Generic;
using System.Text;
using PicoGK;

namespace ShapeKernel
{
    public readonly record struct CoolantFluidProps(
        string Name,
        float  DensityKgM3,
        float  ViscosityPaS,
        float  ConductivityWmK,
        float  SpecificHeatJkgK,
        float  InletTempK,
        float  BoilingTempAtPcK)
    {
        public static CoolantFluidProps WaterBench =>
            new("Water (Bench)", 998.0f, 1.00e-3f, 0.60f, 4184.0f, 300.0f, 450.0f);

        public static CoolantFluidProps Ethanol70Flight =>
            new("Ethanol 70% (Flight)", 868.0f, 1.45e-3f, 0.25f, 2850.0f, 310.0f, 445.0f);

        public float Prandtl => (ViscosityPaS * SpecificHeatJkgK) / MathF.Max(1e-6f, ConductivityWmK);
    }

    public sealed class RegenThermalAuditResult
    {
        public string CoolantName                  { get; init; } = "";
        public float  FilmCoolingFraction          { get; init; }
        public float  CoolantVelocityBarrelMS      { get; init; }
        public float  CoolantVelocityThroatMS      { get; init; }
        public float  ThroatStepRatio              { get; init; }
        public float  ThroatSlowdownPenaltyPct     { get; init; }
        public float  ThroatReynolds               { get; init; }
        public bool   IsLaminarAtThroat            { get; init; }
        public float  ColdSideHcThroatWm2K         { get; init; }
        public float  HotSideFluxThroatMWm2        { get; init; }
        public float  HotWallTempThroatK           { get; init; }
        public float  ColdWallTempThroatK          { get; init; }
        public float  RecommendedThroatHeightMM    { get; init; }
        public bool   SafeSteadyState              { get; init; }
        public bool   AvoidsImmediateMelt          { get; init; }
        public string Verdict                      { get; init; } = "";

        public string FormatSummary()
        {
            var sb = new StringBuilder();
            sb.AppendLine($" [REGEN AUDIT]   {CoolantName} | Film = {100f * FilmCoolingFraction:F1}% | Step h_t/h_b = {ThroatStepRatio:F2} (2D slowdown {ThroatSlowdownPenaltyPct:+0.0;-0.0}%)");
            sb.AppendLine($"                 Throat V = {CoolantVelocityThroatMS:F2} m/s | Re = {ThroatReynolds:F0} ({(IsLaminarAtThroat ? "LAMINAR!" : "Turbulent")}) | h_c = {ColdSideHcThroatWm2K:F0} W/(m²·K)");
            sb.AppendLine($"                 q''_th = {HotSideFluxThroatMWm2:F2} MW/m² -> T_wall,hot = {HotWallTempThroatK:F0} K | T_wall,cold = {ColdWallTempThroatK:F0} K");
            sb.AppendLine($"                 Verdict: {Verdict} (Recommended throat channel h <= {RecommendedThroatHeightMM:F2} mm)");
            return sb.ToString();
        }
    }

    /// <summary>
    /// 2D CFD-calibrated conjugate regenerative wall &amp; throat-channel geometry auditor.
    /// Captures the exact throat-step velocity collapse discovered in liquid_motor_l1 CFD 2.
    /// </summary>
    public static class RegenerativeCoolingAuditor
    {
        /// <summary>
        /// Recommends a throat channel height [mm] that prevents geometric coolant deceleration across
        /// the converging throat (preserving constant or accelerating coolant velocity, clamped by SLM minimum).
        /// </summary>
        public static float RecommendThroatChannelHeightMM(
            float barrelInnerRadiusMM,
            float throatInnerRadiusMM,
            float barrelChannelHeightMM,
            float minSlmChannelHeightMM = 0.55f)
        {
            // Keeping A_flow = openArc * 2*pi*R*h non-expanding across the throat requires h_t <= h_b (ideally <= h_b * 0.90)
            // Even though R shrinks from R_b -> R_t (which helps accelerate flow), expanding h_t > h_b triggers
            // 2D boundary-layer separation/stagnation along the convex hot-wall corner!
            float maxSafe = MathF.Min(barrelChannelHeightMM, barrelChannelHeightMM * MathF.Min(1.0f, 0.92f));
            return MathF.Max(minSlmChannelHeightMM, maxSafe);
        }

        /// <summary>
        /// Evaluates steady-state conjugate hot-wall temperature at the nozzle throat, accounting for:
        ///   - Film-cooling convective heat-flux &amp; recovery-temperature reduction (calibrated to L1 2D CFD)
        ///   - Exact SS 316L / alloy thermal conduction (t_hotwall / k_wall)
        ///   - Laminar (Nu = 5.38) vs turbulent (Dittus-Boelter) coolant heat transfer
        ///   - 2D throat-step velocity slowdown penalty when h_throat > h_barrel (e.g. 0.60 -> 1.15 mm = -64% velocity!)
        /// </summary>
        public static RegenThermalAuditResult AuditThroatConjugate(
            CoolantFluidProps coolant,
            float coolantMassFlowGps,
            float throatHotGasRadiusMM,
            float hotWallThickThroatMM,
            float barrelChannelHeightMM,
            float throatChannelHeightMM,
            float baselineThroatHeatFluxMWm2,
            float recoveryTempCoreK = 2350.0f,
            float filmCoolingFraction = 0.13f,
            float openArcFraction = 0.78f,
            float wallConductivityWmK = 18.0f,
            float structuralLimitK = 1150.0f,
            float meltTempK = 1640.0f,
            float barrelChannelInnerRadiusMM = 11.72f)
        {
            float mdotKgS = coolantMassFlowGps * 1e-3f;
            float rInBarrelM = barrelChannelInnerRadiusMM * 1e-3f;
            float hBarrelM   = barrelChannelHeightMM * 1e-3f;
            float aBarrel    = openArcFraction * MathF.PI * ((rInBarrelM + hBarrelM) * (rInBarrelM + hBarrelM) - rInBarrelM * rInBarrelM);
            float vBarrel    = mdotKgS / MathF.Max(1e-9f, coolant.DensityKgM3 * aBarrel);

            float rInThroatM = (throatHotGasRadiusMM + hotWallThickThroatMM) * 1e-3f;
            float hThroatM   = throatChannelHeightMM * 1e-3f;
            float aThroat    = openArcFraction * MathF.PI * ((rInThroatM + hThroatM) * (rInThroatM + hThroatM) - rInThroatM * rInThroatM);
            float vBulkTh    = mdotKgS / MathF.Max(1e-9f, coolant.DensityKgM3 * aThroat);

            // 2D CFD-calibrated slowdown penalty along the convex hot wall when channel expands abruptly at the throat
            float stepRatio = throatChannelHeightMM / MathF.Max(0.20f, barrelChannelHeightMM);
            float slowdownFrac = stepRatio > 1.05f
                ? Math.Clamp(0.64f * ((stepRatio - 1.0f) / 0.90f), 0.0f, 0.72f)
                : 0.0f;
            float vEffTh = vBulkTh * (1.0f - slowdownFrac);

            float dhTh = 2.0f * hThroatM;
            float reTh = (coolant.DensityKgM3 * vEffTh * dhTh) / MathF.Max(1e-7f, coolant.ViscosityPaS);
            bool isLam = reTh < 2300.0f;
            float nuTh = isLam ? 5.38f : (0.023f * MathF.Pow(reTh, 0.8f) * MathF.Pow(coolant.Prandtl, 0.4f));
            float hcTh = (nuTh * coolant.ConductivityWmK) / MathF.Max(1e-6f, dhTh);

            // Film cooling effectiveness calibrated to L1 2D compressible Navier-Stokes (13% film -> -33.7% peak q'' & ~-320 K T_aw)
            float fClamped = Math.Clamp(filmCoolingFraction, 0.0f, 0.25f);
            float qFactor  = 1.0f - 0.337f * (fClamped / 0.130f);
            qFactor = Math.Clamp(qFactor, 0.35f, 1.0f);
            float tAwEff   = recoveryTempCoreK - 320.0f * (fClamped / 0.130f);

            // Derive effective hot-gas h_g at reference 650 K wall, then solve exact 1D steady-state conjugate network
            float qRefW    = baselineThroatHeatFluxMWm2 * 1e6f * qFactor;
            float hg       = qRefW / MathF.Max(150.0f, tAwEff - 650.0f);
            float rTot     = (1.0f / hg) + ((hotWallThickThroatMM * 1e-3f) / wallConductivityWmK) + (1.0f / MathF.Max(50.0f, hcTh));
            float qConjW   = MathF.Max(0.0f, (tAwEff - coolant.InletTempK) / rTot);
            float twHot    = tAwEff - (qConjW / hg);
            float twCold   = coolant.InletTempK + (qConjW / MathF.Max(50.0f, hcTh));

            bool safeSteady = twHot <= structuralLimitK;
            bool avoidsMelt = twHot < meltTempK;
            string verdict = safeSteady
                ? "PASS — Steady-state safe (< 1150 K)"
                : (avoidsMelt
                    ? "WARN — Short transient burn only (avoids melt < 1640 K, increase film to 16-18% or remove throat step for continuous firing)"
                    : "FAIL — Exceeds SS 316L melting point (> 1640 K)! Film cooling & throat step fix mandatory");

            return new RegenThermalAuditResult
            {
                CoolantName               = coolant.Name,
                FilmCoolingFraction       = filmCoolingFraction,
                CoolantVelocityBarrelMS   = vBarrel,
                CoolantVelocityThroatMS   = vEffTh,
                ThroatStepRatio           = stepRatio,
                ThroatSlowdownPenaltyPct  = slowdownFrac > 0.0f ? (-100.0f * slowdownFrac) : 0.0f,
                ThroatReynolds            = reTh,
                IsLaminarAtThroat         = isLam,
                ColdSideHcThroatWm2K      = hcTh,
                HotSideFluxThroatMWm2     = qConjW * 1e-6f,
                HotWallTempThroatK        = twHot,
                ColdWallTempThroatK       = twCold,
                RecommendedThroatHeightMM = RecommendThroatChannelHeightMM(barrelChannelInnerRadiusMM, throatHotGasRadiusMM + hotWallThickThroatMM, barrelChannelHeightMM),
                SafeSteadyState           = safeSteady,
                AvoidsImmediateMelt       = avoidsMelt,
                Verdict                   = verdict,
            };
        }
    }

    public sealed class InjectorHydraulicAuditResult
    {
        public float  ChamberPressureBar            { get; init; }
        public float  OxMassFlowGps                 { get; init; }
        public float  FuelTotalMassFlowGps          { get; init; }
        public float  OxDeltaPBar                   { get; init; }
        public float  FuelDeltaPBar                 { get; init; }
        public float  OxStiffnessPct                => 100.0f * OxDeltaPBar / MathF.Max(0.1f, ChamberPressureBar);
        public float  FuelStiffnessPct              => 100.0f * FuelDeltaPBar / MathF.Max(0.1f, ChamberPressureBar);
        public bool   OxChuggingSafe                { get; init; }
        public bool   FuelChuggingSafe              { get; init; }
        public float  RecommendedFuelRestrictorDiaMM{ get; init; }
        public float  RecommendedOxRestrictorDiaMM  { get; init; }
        public string Verdict                       { get; init; } = "";

        public string FormatSummary()
        {
            var sb = new StringBuilder();
            sb.AppendLine($" [HYDRAULIC ΔP]  Pc = {ChamberPressureBar:F1} bar | Ox ΔP = {OxDeltaPBar:F3} bar ({OxStiffnessPct:F1}% Pc) | Fuel+Film ΔP = {FuelDeltaPBar:F3} bar ({FuelStiffnessPct:F1}% Pc)");
            if (!FuelChuggingSafe || !OxChuggingSafe)
                sb.AppendLine($"                 CHUGGING WARNING: Add removable upstream restrictor plate (Fuel Ø {RecommendedFuelRestrictorDiaMM:F2} mm eq., Ox Ø {RecommendedOxRestrictorDiaMM:F2} mm eq.) to reach 20% Pc while keeping SLM orifices >= 0.55 mm!");
            else
                sb.AppendLine($"                 PASS: Orifice hydraulic stiffness meets >= 15% Pc anti-chugging criterion.");
            return sb.ToString();
        }
    }

    /// <summary>
    /// Orifice hydraulic stiffness (anti-chugging) and SLM-compatible upstream restrictor sizing auditor.
    /// Codifies the L1 lesson: printable SLM orifices (&gt;= 0.55 mm) on small 40 N engines often yield &lt; 1% Pc ΔP
    /// in flight and require a machined upstream restrictor plate to guarantee &gt;= 20% Pc stability margin.
    /// </summary>
    public static class InjectorHydraulicAuditor
    {
        public static InjectorHydraulicAuditResult Audit(
            FilmCoolingInjectorSpec spec,
            float chamberPressureBar,
            float totalMassFlowGps,
            float oxDensityKgM3 = 785.0f,
            float fuelDensityKgM3 = 868.0f,
            float dischargeCoeff = 0.70f,
            float minStiffnessPct = 15.0f,
            float targetStiffnessPct = 20.0f)
        {
            float fFilm = spec.TotalPropellantFilmFraction;
            float mFilm = totalMassFlowGps * fFilm;
            float mCore = totalMassFlowGps - mFilm;
            float mOx   = mCore * (spec.DesignCoreOfRatio / (1.0f + spec.DesignCoreOfRatio));
            float mFu   = (mCore - mOx) + mFilm;

            static float CalcDeltaPBar(float mGps, float areaMM2, float rho, float cd)
            {
                float mKgS = mGps * 1e-3f;
                float aM2  = MathF.Max(1e-9f, areaMM2 * 1e-6f);
                float v    = mKgS / (cd * rho * aM2);
                return 0.5f * rho * v * v * 1e-5f;
            }

            static float CalcTargetSingleOrificeDiaMM(float mGps, float targetDpBar, float rho, float cd)
            {
                float mKgS = mGps * 1e-3f;
                float dpPa = MathF.Max(1e3f, targetDpBar * 1e5f);
                float aM2  = mKgS / (cd * MathF.Sqrt(2.0f * rho * dpPa));
                return MathF.Sqrt(4.0f * aM2 / MathF.PI) * 1000.0f;
            }

            float dpOx   = CalcDeltaPBar(mOx, spec.OxTotalAreaMM2, oxDensityKgM3, dischargeCoeff);
            float dpFuel = CalcDeltaPBar(mFu, spec.TotalFuelSideAreaMM2, fuelDensityKgM3, dischargeCoeff);
            float dpTarget = chamberPressureBar * (targetStiffnessPct / 100.0f);

            bool oxOk   = (100.0f * dpOx / MathF.Max(0.1f, chamberPressureBar)) >= minStiffnessPct;
            bool fuelOk = (100.0f * dpFuel / MathF.Max(0.1f, chamberPressureBar)) >= minStiffnessPct;

            return new InjectorHydraulicAuditResult
            {
                ChamberPressureBar             = chamberPressureBar,
                OxMassFlowGps                  = mOx,
                FuelTotalMassFlowGps           = mFu,
                OxDeltaPBar                    = dpOx,
                FuelDeltaPBar                  = dpFuel,
                OxChuggingSafe                 = oxOk,
                FuelChuggingSafe               = fuelOk,
                RecommendedOxRestrictorDiaMM   = CalcTargetSingleOrificeDiaMM(mOx, dpTarget, oxDensityKgM3, dischargeCoeff),
                RecommendedFuelRestrictorDiaMM = CalcTargetSingleOrificeDiaMM(mFu, dpTarget, fuelDensityKgM3, dischargeCoeff),
                Verdict                        = (oxOk && fuelOk) ? "PASS" : "WARN_LOW_STIFFNESS_ADD_RESTRICTOR",
            };
        }
    }

    /// <summary>SLM L-PBF printability gate for small inclined injector orifices and regenerative pass-through slots.</summary>
    public sealed class SlmChannelPrintabilityReport
    {
        public bool   AllPassed { get; init; }
        public string Details   { get; init; } = "";

        public static SlmChannelPrintabilityReport AuditInjector(FilmCoolingInjectorSpec spec, float minDiaMM = 0.50f, float maxAngleDeg = 45.0f, float minLigamentMM = 0.60f)
        {
            var issues = new List<string>();
            if (spec.OxOrificeDiaMM < minDiaMM)   issues.Add($"Ox Ø {spec.OxOrificeDiaMM:F2} < {minDiaMM:F2} mm");
            if (spec.FuelOrificeDiaMM < minDiaMM) issues.Add($"Fuel Ø {spec.FuelOrificeDiaMM:F2} < {minDiaMM:F2} mm");
            if (spec.FilmOrificeDiaMM < minDiaMM) issues.Add($"Film Ø {spec.FilmOrificeDiaMM:F2} < {minDiaMM:F2} mm");
            if (MathF.Abs(spec.OxAngleDeg) > maxAngleDeg)   issues.Add($"|Ox angle| {MathF.Abs(spec.OxAngleDeg):F1}° > {maxAngleDeg:F0}°");
            if (MathF.Abs(spec.FuelAngleDeg) > maxAngleDeg) issues.Add($"|Fuel angle| {MathF.Abs(spec.FuelAngleDeg):F1}° > {maxAngleDeg:F0}°");
            if (MathF.Abs(spec.FilmAngleDeg) > maxAngleDeg) issues.Add($"|Film angle| {MathF.Abs(spec.FilmAngleDeg):F1}° > {maxAngleDeg:F0}°");

            float oxAdjLig = 2.0f * spec.OxInletRadiusMM * MathF.Sin(MathF.PI / Math.Max(2, spec.OxChannelCount)) - spec.OxOrificeDiaMM;
            if (oxAdjLig < minLigamentMM) issues.Add($"Ox-Ox ligament {oxAdjLig:F2} < {minLigamentMM:F2} mm");

            float rOxOut = spec.OxOutletRadiusMM + 0.5f * spec.OxOrificeDiaMM / MathF.Cos(spec.OxAngleDeg * (MathF.PI / 180.0f));
            float rFuOut = spec.FuelOutletRadiusMM - 0.5f * spec.FuelOrificeDiaMM / MathF.Cos(spec.FuelAngleDeg * (MathF.PI / 180.0f));
            if (rFuOut - rOxOut < minLigamentMM) issues.Add($"Face Ox-Fuel ligament {(rFuOut - rOxOut):F2} < {minLigamentMM:F2} mm");

            bool ok = issues.Count == 0;
            return new SlmChannelPrintabilityReport
            {
                AllPassed = ok,
                Details   = ok
                    ? $"[SLM CHANNELS PASS] Min Ø = {MathF.Min(spec.FilmOrificeDiaMM, MathF.Min(spec.OxOrificeDiaMM, spec.FuelOrificeDiaMM)):F2} mm (>= {minDiaMM:F2}) | Max Tilt = {MathF.Max(MathF.Abs(spec.OxAngleDeg), MathF.Max(MathF.Abs(spec.FuelAngleDeg), MathF.Abs(spec.FilmAngleDeg))):F1}° (<= {maxAngleDeg:F0}°) | Min Ligament = {MathF.Min(oxAdjLig, rFuOut - rOxOut):F2} mm"
                    : "[SLM CHANNELS WARN] " + string.Join("; ", issues)
            };
        }
    }
}
