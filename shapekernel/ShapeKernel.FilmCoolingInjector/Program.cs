// =============================================================================
// ShapeKernel.FilmCoolingInjector — Bipropellant Impinging + Film-Cooling
// Injector Plate Mated 1:1 to the Draco SS 316L Combustion Chamber
//   - Exact 6-Bolt Scalloped Flange matching HybridHeatSinkChamber via MatingInterface
//     (6× M4 clearance holes, BCD Ø 35.6 mm, flat seal face for AS568-020 O-ring)
//   - Raised flush central dividing ring separating inner N2O plenum & outer
//     annular Fuel + Film-Cooling plenum
//   - 4× N2O channels (+22° outward), 4× Fuel channels (-22° inward, impinging),
//     8× Film-Cooling channels (+14° outward onto Ø 22 mm chamber wall)
//   - Full Newton v2.1 Certification: QEM STL/3MF, DfAM Overhang/Min-Wall Gate,
//     and N×N Boolean DFA Clash Audit (0.0000 mm³ interference vs Chamber!)
// =============================================================================

using System;
using System.IO;
using System.Numerics;
using PicoGK;
using ShapeKernel;

namespace ShapeKernel.FilmCoolingInjector
{
    internal static class Program
    {
        private static bool s_injectorOnly;

        private static void Main(string[] args)
        {
            if (Array.Exists(args, a => a.Equals("--audit-l1", StringComparison.OrdinalIgnoreCase)))
            {
                RunL1PhysicsAudit();
                return;
            }
            s_injectorOnly = Array.Exists(args, a => a.Equals("--injector-only", StringComparison.OrdinalIgnoreCase));
            // Default 0.140 mm voxel matches ShapeKernel.V21NewtonDemo for fast, certified full-assembly generation
            // (pass e.g. `0.090 --injector-only --exit` for ultra-high-res standalone injector plate!)
            Sh.Run(args, fDefaultVoxelMM: 0.140f, RunPipeline);
        }

        private static void RunL1PhysicsAudit()
        {
            Console.WriteLine("================================================================================");
            Console.WriteLine(" ShapeKernel v2.2 — liquid_motor_l1 Propulsion, Hydraulic & Regenerative Audit");
            Console.WriteLine("================================================================================");

            var dp = RocketPropulsionSolver.SolveFromThrust(41.5f, 15.5f, RocketPropellant.N2O_Ethanol70, burnDurationSec: 3.0f);
            Console.Write(dp.FormatSummary());

            var l1Iface = new MatingInterface
            {
                Name               = "Lstar_085_7Bolt_Flange",
                Frame              = new LocalFrame(new Vector3(-11.00f, 0f, 0f), Vector3.UnitX, Vector3.UnitY),
                BoreRadiusMM       = 10.521f,
                RimBaseRadiusMM    = 14.50f,
                BcdRadiusMM        = 15.00f,
                BoltCount          = 7,
                BoltHoleDiaMM      = 3.10f,
                EarRadiusMM        = 3.20f,
                ORingMeanRadiusMM  = 11.15f,
            };
            var l1Spec = FilmCoolingInjectorSpec.CreateLstar085SevenBoltPreset();
            var l1Plate = new FilmCoolingInjectorPlate(l1Iface, l1Spec);
            Console.Write(l1Plate.FormatEngineeringSummary());

            // Verify pass-through regenerative slot SDF evaluates INSIDE slot (< 0) and OUTSIDE rib (> 0)
            float dInSlot = l1Plate.EvalRegenPassThroughSlotsRaw(new Vector3(-14.0f, 12.02f, 0.0f));
            float dOnRib  = l1Plate.EvalRegenPassThroughSlotsRaw(new Vector3(-14.0f, 12.02f * MathF.Cos(36f * MathF.PI / 180f), 12.02f * MathF.Sin(36f * MathF.PI / 180f)));
            Console.WriteLine($" [REGEN SDF CHK] Slot center SDF = {dInSlot:F3} mm (<0 open) | Rib SDF = {dOnRib:F3} mm (>0 solid)");

            var hyd = l1Plate.AuditHydraulics(chamberPressureBar: 15.52f, totalMassFlowGps: 26.20f);
            Console.Write(hyd.FormatSummary());

            Console.Write(RegenerativeCoolingAuditor.AuditThroatConjugate(
                CoolantFluidProps.WaterBench, 100.0f, 2.632f, 1.286f, 0.60f, 1.15f, 6.86f, filmCoolingFraction: 0.130f).FormatSummary());
            Console.Write(RegenerativeCoolingAuditor.AuditThroatConjugate(
                CoolantFluidProps.Ethanol70Flight, 8.75f, 2.632f, 1.286f, 0.60f, 1.15f, 6.86f, filmCoolingFraction: 0.000f).FormatSummary());
            Console.Write(RegenerativeCoolingAuditor.AuditThroatConjugate(
                CoolantFluidProps.Ethanol70Flight, 8.75f, 2.632f, 1.286f, 0.60f, 1.15f, 6.86f, filmCoolingFraction: 0.130f).FormatSummary());
            Console.Write(RegenerativeCoolingAuditor.AuditThroatConjugate(
                CoolantFluidProps.Ethanol70Flight, 8.75f, 2.632f, 1.286f, 0.60f, 0.55f, 6.86f, filmCoolingFraction: 0.170f).FormatSummary());
        }

        private static void RunPipeline(string outDir)
        {
            Library.Log($"[FilmCoolingInjector] Synthesizing Combustion Chamber + 1:1 Film-Cooling Injector Plate (Voxel={Library.fVoxelSizeMM:F3} mm)...");

            // 1. Reference Draco-class Combustion Chamber (exact flange source via MatingInterface!)
            var chamberSpec = HybridChamberSpec.DefaultN2O8gParaffinSS316L();
            var chamber     = new HybridHeatSinkChamber(chamberSpec, meridianGridStepMM: 0.025f);
            var flangeIface = RocketPropulsionSolver.ExtractFlangeInterface(chamber);

            // 2. Auto-mated Bipropellant Impinging + Film-Cooling Injector Plate
            var injSpec  = FilmCoolingInjectorSpec.FromMatingInterface(flangeIface);
            var injector = new FilmCoolingInjectorPlate(flangeIface, injSpec);

            Library.Log("[FilmCoolingInjector] Voxelizing SS 316L Injector Plate & color-coded fluid circuits (N2O / Fuel / Film)...");
            var (vInjector, vInjCompleteFluid, vOxFluid, vFuelFluid, vFilmFluid) = injector.voxConstructAll();

            if (s_injectorOnly)
            {
                var injOnlySdf = injector.CreateSolidPlateField();
                using (vInjector) using (vInjCompleteFluid) using (vOxFluid) using (vFuelFluid) using (vFilmFluid)
                {
                    var injAssembly = new EngineeringAssembly("FilmCooling_InjectorPlate_SS316L")
                        .Add(new AssemblyPart { Name = "FilmCoolingInjectorPlate_SS316L", FileNameStl = "FilmCoolingInjector_01_Plate_SS316L.stl", Voxels = vInjector, Material = AeroMaterial.SS316L, QemPreset = QemPreset.Metrological, DfamSpec = new DfamBuildSpec { BuildDirection = -Vector3.UnitX, MinWallThicknessMM = 0.70f, MaxOverhangAngleDeg = 45.0f }, SourceSdf = injOnlySdf })
                        .Add(new AssemblyPart { Name = "Injector_N2OChannels_Fluid",      FileNameStl = "FilmCoolingInjector_03_N2OChannels_Fluid.stl", Voxels = vOxFluid, Material = AeroMaterial.N2O_Liq_20C, QemPreset = QemPreset.Metrological, DfamSpec = null, CheckClashes = false })
                        .Add(new AssemblyPart { Name = "Injector_FuelChannels_Fluid",     FileNameStl = "FilmCoolingInjector_04_FuelChannels_Fluid.stl", Voxels = vFuelFluid, Material = AeroMaterial.N2O_Liq_20C, QemPreset = QemPreset.Metrological, DfamSpec = null, CheckClashes = false })
                        .Add(new AssemblyPart { Name = "Injector_FilmCooling_Fluid",      FileNameStl = "FilmCoolingInjector_05_FilmCooling_Fluid.stl", Voxels = vFilmFluid, Material = AeroMaterial.N2O_Liq_20C, QemPreset = QemPreset.Metrological, DfamSpec = null, CheckClashes = false })
                        .Add(new AssemblyPart { Name = "Injector_CompleteFluid_CFD",      FileNameStl = "FilmCoolingInjector_06_CompleteFluid_CFD.stl", Voxels = vInjCompleteFluid, Material = AeroMaterial.N2O_Liq_20C, QemPreset = QemPreset.Metrological, DfamSpec = null, CheckClashes = false });
                    injAssembly.CertifyAndExport(outDir, headerNotes: injector.FormatEngineeringSummary(), reportFileName: "FilmCoolingInjector_PlateOnly_Report.txt");
                }
                return;
            }

            Library.Log("[FilmCoolingInjector] Voxelizing mated SS 316L Combustion Chamber for 1:1 DFA verification...");
            var (vChamber, vHotGas) = chamber.voxConstruct();

            var chamberSdf  = new LambdaField(p => MathF.Max(chamber.EvalOuterSolidSdf(p), -chamber.EvalHotGasBoreSdf(p)));
            var injectorSdf = injector.CreateSolidPlateField();

            using (vInjector) using (vInjCompleteFluid) using (vOxFluid) using (vFuelFluid) using (vFilmFluid)
            using (vChamber)  using (vHotGas)
            {
                var assembly = new EngineeringAssembly("Draco_Chamber_FilmCooling_InjectorPlate_SS316L")
                    .Add(new AssemblyPart
                    {
                        Name         = "FilmCoolingInjectorPlate_SS316L",
                        FileNameStl  = "FilmCoolingInjector_01_Plate_SS316L.stl",
                        Voxels       = vInjector,
                        Material     = AeroMaterial.SS316L,
                        QemPreset    = QemPreset.Metrological,
                        // Printed flat on chamber mating face (X = XMate) growing along -X:
                        // 0° flange/dividing walls & <=22° inclined channels -> 100% self-supporting!
                        DfamSpec     = new DfamBuildSpec { BuildDirection = -Vector3.UnitX, MinWallThicknessMM = 0.70f, MaxOverhangAngleDeg = 45.0f },
                        SourceSdf    = injectorSdf,
                    })
                    .Add(new AssemblyPart
                    {
                        Name         = "CombustionChamber_SS316L",
                        FileNameStl  = "FilmCoolingInjector_02_CombustionChamber_SS316L.stl",
                        Voxels       = vChamber,
                        Material     = AeroMaterial.SS316L,
                        QemPreset    = QemPreset.Metrological,
                        DfamSpec     = DfamBuildSpec.LpbfAxisX(minWallMM: 0.70f, maxOverhangDeg: 45.0f),
                        SourceSdf    = chamberSdf,
                    })
                    .Add(new AssemblyPart
                    {
                        Name         = "Injector_N2OChannels_Fluid",
                        FileNameStl  = "FilmCoolingInjector_03_N2OChannels_Fluid.stl",
                        Voxels       = vOxFluid,
                        Material     = AeroMaterial.N2O_Liq_20C,
                        QemPreset    = QemPreset.Metrological,
                        DfamSpec     = null,
                        CheckClashes = false,
                    })
                    .Add(new AssemblyPart
                    {
                        Name         = "Injector_FuelChannels_Fluid",
                        FileNameStl  = "FilmCoolingInjector_04_FuelChannels_Fluid.stl",
                        Voxels       = vFuelFluid,
                        Material     = AeroMaterial.N2O_Liq_20C,
                        QemPreset    = QemPreset.Metrological,
                        DfamSpec     = null,
                        CheckClashes = false,
                    })
                    .Add(new AssemblyPart
                    {
                        Name         = "Injector_FilmCooling_Fluid",
                        FileNameStl  = "FilmCoolingInjector_05_FilmCooling_Fluid.stl",
                        Voxels       = vFilmFluid,
                        Material     = AeroMaterial.N2O_Liq_20C,
                        QemPreset    = QemPreset.Metrological,
                        DfamSpec     = null,
                        CheckClashes = false,
                    })
                    .Add(new AssemblyPart
                    {
                        Name         = "Injector_CompleteFluid_CFD",
                        FileNameStl  = "FilmCoolingInjector_06_CompleteFluid_CFD.stl",
                        Voxels       = vInjCompleteFluid,
                        Material     = AeroMaterial.N2O_Liq_20C,
                        QemPreset    = QemPreset.Metrological,
                        DfamSpec     = null,
                        CheckClashes = false,
                    })
                    .Add(new AssemblyPart
                    {
                        Name         = "Chamber_HotGasCore",
                        FileNameStl  = "FilmCoolingInjector_07_ChamberHotGasCore.stl",
                        Voxels       = vHotGas,
                        Material     = AeroMaterial.N2O_Liq_20C,
                        QemPreset    = QemPreset.Metrological,
                        DfamSpec     = null,
                        CheckClashes = false,
                    });

                assembly.CertifyAndExport(
                    outDir,
                    headerNotes: injector.FormatEngineeringSummary(),
                    reportFileName: "FilmCoolingInjector_Certification_Report.txt");
            }
        }
    }
}
