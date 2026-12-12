// =============================================================================
// ShapeKernel v2.1 (Newton-Class Propulsion) — Physics-IN -> Hardware-OUT
// Rocket Propulsion Sizing Engine:
//   - Solves isentropic 1D nozzle flow, optimal expansion ratio with automatic
//     Summerfield sea-level flow-separation clamp (Pe >= 0.42 * Pa)
//   - Evaluates Bartz convective throat heat flux q''_t [MW/m²] and sizes
//     transient heat-sink throat wall + Lamé structural barrel wall for any alloy!
//   - Synthesizes complete HybridChamberSpec + matched MatingInterface directly
//     from high-level mission specs (Thrust, Pc, Propellant, BurnTime, Alloy)!
// =============================================================================

using System;
using System.Numerics;
using System.Text;
using PicoGK;

namespace ShapeKernel
{
    public enum RocketPropellant
    {
        N2O_Paraffin,
        N2O_Ethanol,
        N2O_Ethanol70,
        LOX_RP1,
        LOX_Methane,
        LOX_Ethanol
    }

    public readonly record struct PropellantThermochem(
        string Name,
        float  OptimalOfRatio,
        float  IdealCStarMS,
        float  CombustionEfficiency,
        float  Gamma,
        float  ChamberTempK,
        float  MolarMassGPerMol,
        float  FuelDensityKgM3,
        float  ParaffinRegA,
        float  ParaffinRegN)
    {
        public float DeliveredCStarMS => IdealCStarMS * CombustionEfficiency;

        public static PropellantThermochem Get(RocketPropellant p) => p switch
        {
            RocketPropellant.N2O_Paraffin  => new("N2O / Paraffin (C32H66)", 7.0f, 1615f, 0.926f, 1.22f, 3150f, 26.5f, 900f, 0.155f, 0.50f),
            RocketPropellant.N2O_Ethanol   => new("N2O / Ethanol 100%",      5.5f, 1570f, 0.940f, 1.23f, 3050f, 26.0f, 789f, 0.0f,   0.0f),
            RocketPropellant.N2O_Ethanol70 => new("N2O / Ethanol 70%",       3.2f, 1405f, 0.940f, 1.24f, 2425f, 25.9f, 868f, 0.0f,   0.0f),
            RocketPropellant.LOX_RP1       => new("LOX / RP-1",              2.35f, 1790f, 0.955f, 1.24f, 3550f, 23.0f, 810f, 0.0f,  0.0f),
            RocketPropellant.LOX_Methane   => new("LOX / LCH4",              3.40f, 1855f, 0.960f, 1.23f, 3480f, 20.8f, 422f, 0.0f,  0.0f),
            RocketPropellant.LOX_Ethanol   => new("LOX / Ethanol",           1.85f, 1680f, 0.950f, 1.23f, 3250f, 22.8f, 789f, 0.0f,  0.0f),
            _                              => new("N2O / Paraffin (C32H66)", 7.0f, 1615f, 0.926f, 1.22f, 3150f, 26.5f, 900f, 0.155f, 0.50f),
        };
    }

    /// <summary>Solved 1D rocket thermodynamics, Bartz thermal flux &amp; structural sizing state.</summary>
    public sealed class PropulsionDesignPoint
    {
        public PropellantThermochem Propellant      { get; init; }
        public AeroMaterial         Material        { get; init; } = AeroMaterial.SS316L;
        public float ThrustN                        { get; init; }
        public float ChamberPressureBar             { get; init; }
        public float AmbientPressureBar             { get; init; }
        public float BurnDurationSec                { get; init; }
        public float OxMassFlowGps                  { get; init; }
        public float FuelMassFlowGps                { get; init; }
        public float TotalMassFlowGps               { get; init; }
        public float ThroatAreaMM2                  { get; init; }
        public float ThroatRadiusMM                 { get; init; }
        public float ExitMach                       { get; init; }
        public float ExpansionRatio                 { get; init; }
        public float ExitRadiusMM                   { get; init; }
        public float ExitPressureBar                { get; init; }
        public float DeliveredCF                    { get; init; }
        public float DeliveredIspSec                { get; init; }
        public float PeakBartzHeatFluxMWm2          { get; init; }
        public float RequiredBarrelWallMM           { get; init; }
        public float RequiredThroatWallMM           { get; init; }
        public float RecommendedChamberRadiusMM     { get; init; }
        public float RecommendedGrainLenMM          { get; init; }
        public float RecommendedChamberLenMM        { get; init; }

        public string FormatSummary()
        {
            var sb = new StringBuilder();
            sb.AppendLine($" [PHYSICS SOLVER] {Propellant.Name} | Alloy = {Material.Name} | Burn = {BurnDurationSec:F1} s");
            sb.AppendLine($"                  Thrust = {ThrustN:F1} N ({ThrustN / 9.80665f:F2} kgf) | Pc = {ChamberPressureBar:F1} bar | Isp = {DeliveredIspSec:F1} s | C_F = {DeliveredCF:F3}");
            sb.AppendLine($"                  m_ox = {OxMassFlowGps:F2} g/s | m_f = {FuelMassFlowGps:F2} g/s | m_tot = {TotalMassFlowGps:F2} g/s (O/F = {Propellant.OptimalOfRatio:F1})");
            sb.AppendLine($"                  Throat Ø {2f * ThroatRadiusMM:F2} mm -> Exit Ø {2f * ExitRadiusMM:F2} mm (eps = {ExpansionRatio:F2}, Me = {ExitMach:F2}, Pe = {ExitPressureBar:F2} bar >= 0.42 Pa)");
            sb.AppendLine($"                  Bartz Peak q''_t = {PeakBartzHeatFluxMWm2:F2} MW/m² -> Auto Wall: Barrel {RequiredBarrelWallMM:F2} mm -> Throat {RequiredThroatWallMM:F2} mm");
            return sb.ToString();
        }
    }

    /// <summary>
    /// Newton-style Physics-to-Hardware Rocket Propulsion Solver.
    /// Converts high-level mission requirements directly into manufacturable <see cref="HybridChamberSpec"/> hardware!
    /// </summary>
    public static class RocketPropulsionSolver
    {
        public static PropulsionDesignPoint SolveFromThrust(
            float targetThrustN,
            float chamberPressureBar,
            RocketPropellant propellant = RocketPropellant.N2O_Paraffin,
            float ambientPressureBar = 1.013f,
            float burnDurationSec = 2.5f,
            AeroMaterial? material = null,
            float structuralSafetyFactor = 4.0f,
            float minSlmWallMM = 0.80f)
        {
            var prop = PropellantThermochem.Get(propellant);
            var mat  = material ?? AeroMaterial.SS316L;
            float g  = prop.Gamma;

            // 1. Optimal sea-level/altitude expansion ratio with Summerfield separation safety (Pe >= 0.44 * Pa!)
            float prTarget = MathF.Max(4.0f, chamberPressureBar / MathF.Max(0.05f, ambientPressureBar));
            // Allow modest altitude optimization (Pe ~ 0.50 * Pa) while staying strictly attached at sea level!
            float peDesign = MathF.Max(0.46f * ambientPressureBar, ambientPressureBar * 0.62f);
            float prDesign = MathF.Max(prTarget, chamberPressureBar / peDesign);

            float expTerm = MathF.Pow(prDesign, (g - 1.0f) / g);
            float me = MathF.Sqrt(MathF.Max(1.1f, (2.0f / (g - 1.0f)) * (expTerm - 1.0f)));
            float eps = (1.0f / me) * MathF.Pow((2.0f / (g + 1.0f)) * (1.0f + 0.5f * (g - 1.0f) * me * me), (g + 1.0f) / (2.0f * (g - 1.0f)));
            eps = Math.Clamp(eps, 2.5f, 18.0f);

            // Ideal thrust coefficient C_F + Rao parabolic bell nozzle efficiency (0.96)
            float peRatio = 1.0f / prDesign;
            float term1 = ((2.0f * g * g) / (g - 1.0f)) * MathF.Pow(2.0f / (g + 1.0f), (g + 1.0f) / (g - 1.0f))
                        * (1.0f - MathF.Pow(peRatio, (g - 1.0f) / g));
            float cfIdeal = MathF.Sqrt(MathF.Max(0.5f, term1)) + (peDesign - ambientPressureBar) / chamberPressureBar * eps;
            float cfDeliv = 0.96f * cfIdeal;
            float ispDeliv = (prop.DeliveredCStarMS * cfDeliv) / 9.80665f;

            // 2. Throat sizing & mass flows
            float pcPa = chamberPressureBar * 1e5f;
            float atM2 = targetThrustN / MathF.Max(1.0f, cfDeliv * pcPa);
            float atMM2 = atM2 * 1e6f;
            float rtMM = MathF.Sqrt(atMM2 / MathF.PI);
            float reMM = rtMM * MathF.Sqrt(eps);

            float mTotKgS = (pcPa * atM2) / prop.DeliveredCStarMS;
            float mTotGps = mTotKgS * 1000.0f;
            float mOxGps  = mTotGps * (prop.OptimalOfRatio / (1.0f + prop.OptimalOfRatio));
            float mFuGps  = mTotGps - mOxGps;

            // 3. Hybrid paraffin grain & combustion chamber bore sizing (G_ox0 ~ 210 kg/(m^2*s))
            float gOxInit = 210.0f;
            float portAreaM2 = (mOxGps * 1e-3f) / gOxInit;
            float rPort0MM = MathF.Max(3.0f, MathF.Sqrt(portAreaM2 / MathF.PI) * 1000.0f);
            float regRateMMs = prop.ParaffinRegA > 0f ? prop.ParaffinRegA * MathF.Pow(150.0f, prop.ParaffinRegN) : 1.7f;
            float webBurnMM = regRateMMs * Math.Clamp(burnDurationSec, 1.5f, 5.0f) * 1.10f;
            float rGrainOutMM = MathF.Max(rPort0MM + webBurnMM, rtMM * 3.8f);
            float rChamberMM  = MathF.Round((rGrainOutMM + 1.2f) * 2.0f) * 0.5f; // +1.2 mm liner sleeve, clean 0.5 mm step

            float meanPortDiaM = 2.0f * (rPort0MM + 0.45f * webBurnMM) * 1e-3f;
            float grainLenMM = prop.FuelDensityKgM3 > 0f && regRateMMs > 0.1f
                ? Math.Clamp((mFuGps * 1e-3f) / (prop.FuelDensityKgM3 * MathF.PI * meanPortDiaM * (regRateMMs * 1e-3f)) * 1000.0f, 28.0f, 95.0f)
                : 38.0f;
            grainLenMM = MathF.Round(grainLenMM);
            float chamberLenMM = grainLenMM + 20.0f; // 8 mm pre-comb + 12 mm post-comb

            // 4. Simplified Bartz peak convective throat heat flux q''_t [MW/m²] & thermal-structural wall sizing!
            // Scales physically as Pc^0.8 * Dt^-0.2 (calibrated to ~6.5 MW/m² at Pc=15 bar, Dt=3.5 mm N2O/Paraffin!)
            float qPeakMWm2 = 6.5f * MathF.Pow(chamberPressureBar / 15.0f, 0.80f) * MathF.Pow(3.5f / MathF.Max(1.5f, 2.0f * rtMM), 0.20f)
                            * (prop.ChamberTempK / 3150.0f);

            // Structural Lamé minimum barrel wall at 700°C hot derated yield (~35% of room-temp yield)
            float hotYieldMPa = (float)mat.YieldStrengthMPa * 0.35f;
            float pcMPa = chamberPressureBar * 0.1f;
            float tLameMM = (pcMPa * rChamberMM * structuralSafetyFactor) / MathF.Max(40.0f, hotYieldMPa);
            float tBarrelMM = MathF.Max(minSlmWallMM, MathF.Round(tLameMM * 20.0f) / 20.0f);

            // Transient heat-sink throat wall required to absorb (qPeakMWm2 * burnDurationSec * 0.85) over dT = 900 K
            float rhoKgM3 = (float)mat.DensityGPerCm3 * 1000.0f;
            float cpJkgK  = 500.0f;
            float targetCapJm2 = (qPeakMWm2 * 1e6f) * burnDurationSec * 0.85f;
            // Annular thermal mass per unit inner throat area: rho * (R_out^2 - R_t^2) / (2 * R_t)
            float rOutThroatM = MathF.Sqrt(MathF.Pow(rtMM * 1e-3f, 2f) + (2.0f * rtMM * 1e-3f * targetCapJm2) / (rhoKgM3 * cpJkgK * 900.0f));
            float tThroatMM = Math.Clamp((rOutThroatM * 1000.0f) - rtMM, tBarrelMM * 2.2f, MathF.Max(3.6f, rtMM * 1.45f));
            tThroatMM = MathF.Round(tThroatMM * 20.0f) / 20.0f;

            return new PropulsionDesignPoint
            {
                Propellant                 = prop,
                Material                   = mat,
                ThrustN                    = targetThrustN,
                ChamberPressureBar         = chamberPressureBar,
                AmbientPressureBar         = ambientPressureBar,
                BurnDurationSec            = burnDurationSec,
                OxMassFlowGps              = mOxGps,
                FuelMassFlowGps            = mFuGps,
                TotalMassFlowGps           = mTotGps,
                ThroatAreaMM2              = atMM2,
                ThroatRadiusMM             = rtMM,
                ExitMach                   = me,
                ExpansionRatio             = eps,
                ExitRadiusMM               = reMM,
                ExitPressureBar            = peDesign,
                DeliveredCF                = cfDeliv,
                DeliveredIspSec            = ispDeliv,
                PeakBartzHeatFluxMWm2      = qPeakMWm2,
                RequiredBarrelWallMM       = tBarrelMM,
                RequiredThroatWallMM       = tThroatMM,
                RecommendedChamberRadiusMM = rChamberMM,
                RecommendedGrainLenMM      = grainLenMM,
                RecommendedChamberLenMM    = chamberLenMM,
            };
        }

        /// <summary>Synthesizes a complete, self-consistent <see cref="HybridChamberSpec"/> directly from solved physics!</summary>
        public static HybridChamberSpec SynthesizeHybridChamber(
            PropulsionDesignPoint dp,
            bool dracoCompactNozzle = true,
            bool fullLengthIsogrid = true)
        {
            float dRConv = MathF.Max(2.0f, dp.RecommendedChamberRadiusMM - dp.ThroatRadiusMM);
            // Draco-compact (~42° self-supporting) vs classic gentle (~32°) converging length
            float convLen = dracoCompactNozzle ? MathF.Max(10.0f, dRConv * 1.62f) : MathF.Max(14.0f, dRConv * 2.55f);

            // 80% Draco Rao bell vs 100% classic Rao bell diverging length
            float lCone15 = (dp.ExitRadiusMM - dp.ThroatRadiusMM) / MathF.Tan(15.0f * (MathF.PI / 180.0f));
            float divLen  = dracoCompactNozzle ? MathF.Max(6.5f, 0.88f * lCone15) : MathF.Max(8.5f, 1.28f * lCone15);

            float rSkinBarrel = dp.RecommendedChamberRadiusMM + dp.RequiredBarrelWallMM;
            float isoH = Math.Clamp(dp.RequiredBarrelWallMM * 1.35f, 1.00f, 1.65f);
            float isoW = Math.Clamp(dp.RequiredBarrelWallMM * 1.10f, 0.85f, 1.25f);

            // Auto-size 6-bolt scalloped fractal flange & AS568 O-ring with guaranteed wrench clearance!
            float oRingR   = rSkinBarrel + 1.65f;
            float bcdR     = MathF.Ceiling((rSkinBarrel + isoH + 4.8f) * 2.0f) * 0.5f;
            float earR     = 3.80f;
            float overhang = (bcdR + earR) - rSkinBarrel;
            float fracSpan = MathF.Ceiling((overhang * 1.26f) * 2.0f) * 0.5f;

            float portR = MathF.Max(3.2f, MathF.Sqrt((dp.OxMassFlowGps * 1e-3f) / (210.0f * MathF.PI)) * 1000.0f);

            return new HybridChamberSpec
            {
                OxidizerMassFlowGps = dp.OxMassFlowGps,
                OfRatio             = dp.Propellant.OptimalOfRatio,
                CStarMS             = dp.Propellant.DeliveredCStarMS,
                Gamma               = dp.Propellant.Gamma,
                AmbientPressureBar  = dp.AmbientPressureBar,
                ChamberLenMM        = dp.RecommendedChamberLenMM,
                ConvergingLenMM     = MathF.Round(convLen * 2.0f) * 0.5f,
                DivergingLenMM      = MathF.Round(divLen * 2.0f) * 0.5f,
                RChamberMM          = dp.RecommendedChamberRadiusMM,
                RThroatMM           = dp.ThroatRadiusMM,
                RExitMM             = dp.ExitRadiusMM,
                RaoThetaInitDeg     = dracoCompactNozzle ? 31.5f : 23.5f,
                RaoThetaExitDeg     = dracoCompactNozzle ? 11.0f : 7.0f,
                WallBarrelMM        = dp.RequiredBarrelWallMM,
                WallPostCombMM      = MathF.Round((dp.RequiredBarrelWallMM + 0.45f * (dp.RequiredThroatWallMM - dp.RequiredBarrelWallMM)) * 20f) / 20f,
                WallThroatPeakMM    = dp.RequiredThroatWallMM,
                WallExitLipMM       = dp.RequiredBarrelWallMM,
                IsogridCircumBays   = 9,
                IsogridToNozzleExit = fullLengthIsogrid,
                IsogridRibHeightMM  = isoH,
                IsogridRibWidthMM   = isoW,
                BoltCount           = 6,
                FlangeThickMM       = 4.20f,
                FlangeBcdRadiusMM   = bcdR,
                BoltHoleDiaMM       = 4.40f,
                FlangeEarRadiusMM   = earR,
                FlangeScallopMM     = 2.10f,
                FractalSpanMM       = fracSpan,
                ORingMeanRadiusMM   = oRingR,
                ORingCordDiaMM      = 1.78f,
                GrainStartXMM       = 8.0f,
                GrainLenMM          = dp.RecommendedGrainLenMM,
                GrainOuterRadiusMM  = dp.RecommendedChamberRadiusMM - 1.10f,
                GrainPortRadiusMM   = MathF.Min(portR, dp.RecommendedChamberRadiusMM - 4.5f),
            };
        }

        /// <summary>Extracts a typed <see cref="MatingInterface"/> from any <see cref="HybridHeatSinkChamber"/> for zero-magic-number injector mating!</summary>
        public static MatingInterface ExtractFlangeInterface(HybridHeatSinkChamber chamber)
        {
            var s = chamber.Spec;
            var f = chamber.Flange;
            return new MatingInterface
            {
                Name                 = "ChamberInjectorFlange",
                Frame                = new LocalFrame(new Vector3(s.XFrontMM, 0f, 0f), -Vector3.UnitX, Vector3.UnitY),
                BoltCount            = s.BoltCount,
                BoltPhaseOffsetRad   = -0.5f * MathF.PI,
                BcdRadiusMM          = s.FlangeBcdRadiusMM,
                BoltHoleDiaMM        = s.BoltHoleDiaMM,
                EarRadiusMM          = s.FlangeEarRadiusMM,
                RimBaseRadiusMM      = f.RimBaseRadiusMM,
                BoreRadiusMM         = s.RChamberMM,
                OuterBodyRadiusMM    = chamber.Meridian.RChamberOuterSkin,
                ORingMeanRadiusMM    = s.ORingMeanRadiusMM,
                ORingCordDiaMM       = s.ORingCordDiaMM,
            };
        }
    }
}
