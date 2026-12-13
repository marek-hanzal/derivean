// 411 lines. All CPU suites share this registry, command-line filter, scheduling and result reporting.
#include "SimulationTestSupport.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <exception>
#include <string_view>
#include <thread>
#include <vector>

namespace derivean::simulation::test {
int runLavaBoundaryTests();
int runLavaChannelTests();
int runLavaOverlapTests();
int runLavaSampleTests();
int runLavaCutsTests();
int runLavaPulseTests();
int runLavaArchiveTests();
int runLavaCoolingTests();
int runLavaReliefTests();
int runLavaVelocityTests();
int runLavaProbeTests();
int runLavaDrainageTests();
int runLavaRoutingTests();
int runLavaBurialTests();
int runLavaPartitionTests();
int runLavaSectorTests();
int runMagmaReferenceTests();
int runMagmaProbeTests();
int runFissureVelocityTests();
int runMagmaValidationTests();
int runMagmaArchiveTests();
int runMagmaSourceTests();
int runMagmaContactTests();
int runMagmaReplayTests();
int runMagmaCheckpointTests();
int runMagmaDonorTests();
int runMagmaCoolingTests();
int runMagmaOutletTests();
int runMagmaTraceTests();
int runMagmaFractionTests();
int runWorldGeometryTests();
int runVoxelIntersectionTests();
int runWorldMaterialTests();
int runMaterialLayoutTests();
int runMaterialContactTests();
int runMovingPartTests();
int runMovingGeometryTests();
int runMaterialBalanceTests();
int runPreparedProportionTests();
int runFaceTransferTests();
int runMaterialTransferTests();
int runCarriedCutTests();
int runCheckpointTests();
int runGeographicCoordinatesTests();
int runMaterialPropertiesTests();
int runPlanetChronologyTests();
int runInitialInventoryTests();
int runInitialEnergyFieldTests();
int runMantleRheologyTests();
int runMantleMixingTests();
int runMantleCirculationTests();
int runMantleExchangeTests();
int runUniformTransportTests();
int runMantleTransportTests();
int runUnderthrustTerrainTests();
int runTerrainBaseTests();
int runTerrainRiftTests();
int runTerrainPointTests();
int runTerrainRiftBalanceTests();
int runTerrainSampleTests();
int runTerrainPublicationTests();
int runTerrainReplayTests();
int runThrustTransportTests();
int runThrustDriveTests();
int runPlateBendingTests();
int runThrustProfileTests();
int runUnderthrustArchiveTests();
int runThrustBalanceTests();
int runThrustLoadTests();
int runUnderthrustSectionTests();
int runInterfaceSectorTests();
int runUnderthrustHistoryTests();
int runPlateTractionTests();
int runCompressiveYieldTests();
int runSlipTransportTests();
int runSlipResponseTests();
int runSphericalTractionTests();
int runReliefPotentialTests();
int runDeepShearTests();
int runShearSeriesTests();
int runBuoyancyOperatorTests();
int runLidExchangeTests();
int runLayeredResponseTests();
int runCounterflowHeatTests();
int runBuoyancyLoadTests();
int runLayeredRelaxationTests();
int runPlateLayerMotionTests();
int runSheetContinuityTests();
int runReliefRelaxationTests();
int runBasalBoundaryTests();
int runBasalSupportTests();
int runIsostasyTests();
int runReliefProfileTests();
int runReliefArchiveTests();
int runBasalSettlementTests();
int runSilicateStrengthTests();
int runFractureSectionTests();
int runFaultProbeTests();
int runFaultIndexTests();
int runFaultHistoryTests();
int runFaultResponseTests();
int runPlateContactTests();
int runLayerMotionTests();
int runPlateRheologyTests();
int runPlateBalanceTests();
int runPlateProbeTests();
int runPlateRegionsTests();
int runPlateTransportTests();
int runSurfaceStrainTests();
int runShellSupportTests();
int runFreeSurfaceTests();
int runMantleHistoryTests();
int runThermalArchiveTests();
int runMeanSunlightTests();
int runThermalContactTests();
int runThermalExchangeTests();
int runSilicateThermalTests();
int runSilicateSampleTests();
int runHydrostaticTests();
int runHydrostaticArchiveTests();
int runPlanetStateTests();
int runPlanetCheckpointTests();
int runPlanetProbeTests();
int runAstronomyCalendarAndBoundaryTests();
int runAstronomyOrbitalAndTidalSpinTests();
int runTidalRotationIntegralTests();
int runTidalDeepEpochPrecisionTests();
int runTidalClampedFloorContinuityTests();
int runSimulationClockTickAndToleranceTests();
int runSimulationClockRolloverContinuityTests();
int runSignedClockOffsetContinuityTests();
int runLunarAstronomyTests();
int runSolarCoronaTests();
int runSolarOrbitTests();
int runInsolationTests();
int runSynchronousTidalSpinTests();

using TestFunction = int (*)();

struct SimulationTestSuite {
    const char* name;
    TestFunction core = nullptr;
    TestFunction integration = nullptr;
};

constexpr SimulationTestSuite simulationTestSuites[]{
    {.name = "lavaBoundary", .core = runLavaBoundaryTests},
    {.name = "lavaChannel", .core = runLavaChannelTests},
    {.name = "lavaOverlap", .core = runLavaOverlapTests},
    {.name = "lavaSample", .core = runLavaSampleTests},
    {.name = "lavaCuts", .core = runLavaCutsTests},
    {.name = "lavaPulse", .core = runLavaPulseTests},
    {.name = "lavaArchive", .core = runLavaArchiveTests},
    {.name = "lavaCooling", .core = runLavaCoolingTests},
    {.name = "lavaRelief", .core = runLavaReliefTests},
    {.name = "lavaVelocity", .core = runLavaVelocityTests},
    {.name = "lavaProbe", .core = runLavaProbeTests},
    {.name = "lavaDrainage", .core = runLavaDrainageTests},
    {.name = "lavaRouting", .core = runLavaRoutingTests},
    {.name = "lavaBurial", .core = runLavaBurialTests},
    {.name = "lavaPartition", .core = runLavaPartitionTests},
    {.name = "lavaSector", .core = runLavaSectorTests},
    {.name = "magmaReference", .core = runMagmaReferenceTests},
    {.name = "magmaProbe", .core = runMagmaProbeTests},
    {.name = "fissureVelocity", .core = runFissureVelocityTests},
    {.name = "magmaValidation", .core = runMagmaValidationTests},
    {.name = "magmaArchive", .integration = runMagmaArchiveTests},
    {.name = "magmaSource", .core = runMagmaSourceTests},
    {.name = "magmaContact", .core = runMagmaContactTests},
    {.name = "magmaReplay", .core = runMagmaReplayTests},
    {.name = "magmaCheckpoint", .integration = runMagmaCheckpointTests},
    {.name = "magmaDonor", .core = runMagmaDonorTests},
    {.name = "magmaCooling", .core = runMagmaCoolingTests},
    {.name = "magmaOutlet", .core = runMagmaOutletTests},
    {.name = "magmaTrace", .core = runMagmaTraceTests},
    {.name = "magmaFraction", .core = runMagmaFractionTests},
    {.name = "initialEnergyField", .core = runInitialEnergyFieldTests},
    {.name = "initialInventory", .core = runInitialInventoryTests},
    {.name = "mantleRheology", .core = runMantleRheologyTests},
    {.name = "mantleMixing", .core = runMantleMixingTests},
    {.name = "mantleCirculation", .core = runMantleCirculationTests},
    {.name = "mantleExchange", .core = runMantleExchangeTests},
    {.name = "uniformTransport", .core = runUniformTransportTests},
    {.name = "mantleTransport", .core = runMantleTransportTests},
    {.name = "underthrustTerrain", .core = runUnderthrustTerrainTests},
    {.name = "terrainBase", .core = runTerrainBaseTests},
    {.name = "terrainRift", .core = runTerrainRiftTests},
    {.name = "terrainPoint", .core = runTerrainPointTests},
    {.name = "terrainRiftBalance", .core = runTerrainRiftBalanceTests},
    {.name = "terrainSample", .core = runTerrainSampleTests},
    {.name = "terrainPublication", .core = runTerrainPublicationTests, .integration = runTerrainReplayTests},
    {.name = "thrustTransport", .integration = runThrustTransportTests},
    {.name = "thrustDrive", .core = runThrustDriveTests},
    {.name = "plateBending", .core = runPlateBendingTests},
    {.name = "thrustProfile", .core = runThrustProfileTests},
    {.name = "underthrustArchive", .integration = runUnderthrustArchiveTests},
    {.name = "thrustBalance", .core = runThrustBalanceTests},
    {.name = "thrustLoad", .core = runThrustLoadTests},
    {.name = "underthrustSection", .core = runUnderthrustSectionTests},
    {.name = "interfaceSector", .core = runInterfaceSectorTests},
    {.name = "underthrustHistory", .integration = runUnderthrustHistoryTests},
    {.name = "plateTraction", .core = runPlateTractionTests},
    {.name = "compressiveYield", .core = runCompressiveYieldTests},
    {.name = "slipTransport", .core = runSlipTransportTests},
    {.name = "slipResponse", .core = runSlipResponseTests},
    {.name = "sphericalTraction", .core = runSphericalTractionTests},
    {.name = "reliefPotential", .core = runReliefPotentialTests},
    {.name = "deepShear", .core = runDeepShearTests},
    {.name = "shearSeries", .core = runShearSeriesTests},
    {.name = "buoyancyOperator", .core = runBuoyancyOperatorTests},
    {.name = "lidExchange", .core = runLidExchangeTests},
    {.name = "layeredResponse", .core = runLayeredResponseTests},
    {.name = "counterflowHeat", .core = runCounterflowHeatTests},
    {.name = "buoyancyLoad", .core = runBuoyancyLoadTests},
    {.name = "layeredRelaxation", .core = runLayeredRelaxationTests},
    {.name = "plateLayerMotion", .core = runPlateLayerMotionTests},
    {.name = "sheetContinuity", .core = runSheetContinuityTests},
    {.name = "reliefRelaxation", .core = runReliefRelaxationTests},
    {.name = "basalBoundary", .core = runBasalBoundaryTests},
    {.name = "basalSupport", .core = runBasalSupportTests},
    {.name = "isostasy", .core = runIsostasyTests},
    {.name = "reliefProfile", .core = runReliefProfileTests, .integration = runReliefArchiveTests},
    {.name = "basalSettlement", .core = runBasalSettlementTests},
    {.name = "silicateStrength", .core = runSilicateStrengthTests},
    {.name = "fractureSection", .core = runFractureSectionTests},
    {.name = "faultProbe", .core = runFaultProbeTests},
    {.name = "faultIndex", .core = runFaultIndexTests},
    {.name = "faultHistory", .core = runFaultHistoryTests},
    {.name = "faultResponse", .core = runFaultResponseTests},
    {.name = "plateContact", .core = runPlateContactTests},
    {.name = "layerMotion", .core = runLayerMotionTests},
    {.name = "plateRheology", .core = runPlateRheologyTests},
    {.name = "plateBalance", .core = runPlateBalanceTests},
    {.name = "plateProbe", .core = runPlateProbeTests},
    {.name = "plateRegions", .core = runPlateRegionsTests},
    {.name = "plateTransport", .integration = runPlateTransportTests},
    {.name = "surfaceStrain", .core = runSurfaceStrainTests},
    {.name = "shellSupport", .core = runShellSupportTests},
    {.name = "freeSurface", .core = runFreeSurfaceTests},
    {.name = "mantleHistory", .integration = runMantleHistoryTests},
    {.name = "thermalArchive", .integration = runThermalArchiveTests},
    {.name = "meanSunlight", .core = runMeanSunlightTests},
    {.name = "thermalContact", .core = runThermalContactTests},
    {.name = "thermalExchange", .core = runThermalExchangeTests},
    {.name = "silicateThermal", .core = runSilicateThermalTests},
    {.name = "silicateSample", .core = runSilicateSampleTests},
    {.name = "hydrostatics", .core = runHydrostaticTests, .integration = runHydrostaticArchiveTests},
    {.name = "planetState", .integration = runPlanetStateTests},
    {.name = "planetCheckpoint", .integration = runPlanetCheckpointTests},
    {.name = "planetProbe", .integration = runPlanetProbeTests},
    {.name = "worldMaterial", .core = runWorldMaterialTests},
    {.name = "materialLayout", .core = runMaterialLayoutTests},
    {.name = "materialContact", .core = runMaterialContactTests},
    {.name = "movingPart", .core = runMovingPartTests},
    {.name = "movingGeometry", .core = runMovingGeometryTests},
    {.name = "preparedProportion", .core = runPreparedProportionTests},
    {.name = "faceTransfer", .core = runFaceTransferTests},
    {.name = "materialTransfer", .core = runMaterialTransferTests},
    {.name = "checkpoint", .integration = runCheckpointTests},
    {.name = "carriedCut", .core = runCarriedCutTests},
    {.name = "materialBalance", .core = runMaterialBalanceTests},
    {.name = "voxelIntersection", .core = runVoxelIntersectionTests},
    {.name = "worldGeometry", .core = runWorldGeometryTests},
    {.name = "geographicCoordinates", .core = runGeographicCoordinatesTests},
    {.name = "materialProperties", .core = runMaterialPropertiesTests},
    {.name = "planetChronology", .core = runPlanetChronologyTests},
    {.name = "astronomyCalendarBoundary", .core = runAstronomyCalendarAndBoundaryTests},
    {.name = "astronomyOrbitalTidalSpin", .core = runAstronomyOrbitalAndTidalSpinTests},
    {.name = "tidalRotationIntegral", .core = runTidalRotationIntegralTests},
    {.name = "tidalDeepEpochPrecision", .core = runTidalDeepEpochPrecisionTests},
    {.name = "tidalClampedFloor", .core = runTidalClampedFloorContinuityTests},
    {.name = "simulationClockTicks", .core = runSimulationClockTickAndToleranceTests},
    {.name = "simulationClockRollover", .core = runSimulationClockRolloverContinuityTests},
    {.name = "signedClockOffsetContinuity", .core = runSignedClockOffsetContinuityTests},
    {.name = "lunarAstronomy", .core = runLunarAstronomyTests},
    {.name = "solarOrbit", .core = runSolarOrbitTests},
    {.name = "insolation", .core = runInsolationTests},
    {.name = "solarCorona", .core = runSolarCoronaTests},
    {.name = "synchronousTidalSpin", .core = runSynchronousTidalSpinTests},
};

} // namespace derivean::simulation::test

int main(int argumentCount, char* argumentValues[]) try {
    using namespace derivean::simulation::test;
    std::vector<std::string_view> requestedNames;
    std::string_view group = "all";
    bool verbose = false;
    for (int index = 1; index < argumentCount; ++index) {
        const std::string_view argument{argumentValues[index]};
        if (argument == "--only" && index + 1 < argumentCount) {
            requestedNames.emplace_back(argumentValues[++index]);
        } else if (argument == "--group" && group == "all" && index + 1 < argumentCount) {
            group = argumentValues[++index];
            if (group != "core" && group != "integration") {
                std::fprintf(stderr, "Expected --group core or --group integration\n");
                return 2;
            }
        } else if (argument == "--verbose") {
            verbose = true;
        } else {
            std::fprintf(stderr,
                         "Usage: simulation-tests [--group core|integration] [--only <suite> ...] [--verbose]\n");
            return 2;
        }
    }

    std::vector<SimulationTestSuite> scheduledSuites;
    for (auto suite : simulationTestSuites) {
        if (!requestedNames.empty() && std::ranges::find(requestedNames, suite.name) == requestedNames.end()) {
            continue;
        }
        if (group == "core") {
            suite.integration = nullptr;
        } else if (group == "integration") {
            suite.core = nullptr;
        }
        if (suite.core || suite.integration) {
            scheduledSuites.push_back(suite);
        }
    }
    for (const auto name : requestedNames) {
        if (std::ranges::find(scheduledSuites, name, &SimulationTestSuite::name) == scheduledSuites.end()) {
            std::fprintf(stderr, "Unknown or empty simulation suite in %.*s: %.*s\n", static_cast<int>(group.size()),
                         group.data(), static_cast<int>(name.size()), name.data());
            return 2;
        }
    }
    if (scheduledSuites.empty()) {
        std::fprintf(stderr, "No simulation tests selected.\n");
        return 2;
    }

    const auto start = std::chrono::steady_clock::now();
    const std::size_t workerCount =
        std::min<std::size_t>(scheduledSuites.size(), std::clamp(std::thread::hardware_concurrency(), 1U, 8U));
    std::atomic<std::size_t> nextWorkIndex{0U};
    std::atomic<std::size_t> checks{0U};
    std::atomic<int> failures{0};
    // mise starts the binary from @simulation. Print the corresponding repository-root path,
    // preserving sanitizer subdirectories and explicitly supplied executable paths.
    const std::string_view program{argumentValues[0]};
    const char* executable = program.starts_with("../.out/simulation/") ? argumentValues[0] + 3 : argumentValues[0];
    const auto executeSuite = [&](const SimulationTestSuite& suite) {
        const auto suiteStart = std::chrono::steady_clock::now();
        currentTest = {.executable = executable, .suiteName = suite.name, .verbose = verbose};
        int suiteFailures = 0;
        for (const auto run : {suite.core, suite.integration}) {
            if (!run) {
                continue;
            }
            currentTest.groupArguments = run == suite.core ? "--group core " : "--group integration ";
            const auto previousChecks = currentTest.checks;
            try {
                suiteFailures += run();
                if (previousChecks == currentTest.checks) {
                    reportSimulationFailure("Suite ran no checks", std::source_location::current());
                    ++suiteFailures;
                }
            } catch (const std::exception& error) {
                reportSimulationFailure(error.what(), std::source_location::current());
                ++suiteFailures;
            } catch (...) {
                reportSimulationFailure("Unexpected exception", std::source_location::current());
                ++suiteFailures;
            }
        }
        checks += currentTest.checks;
        failures += suiteFailures;
        if (verbose) {
            std::printf("[test-sim] %-34s %zu checks in %.3f s (%s)\n", suite.name, currentTest.checks,
                        std::chrono::duration<double>(std::chrono::steady_clock::now() - suiteStart).count(),
                        suiteFailures == 0 ? "PASS" : "FAIL");
        }
    };
    {
        std::vector<std::jthread> workers;
        workers.reserve(workerCount);
        for (std::size_t index = 0; index < workerCount; ++index) {
            workers.emplace_back([&] {
                for (;;) {
                    const auto slot = nextWorkIndex.fetch_add(1U, std::memory_order_relaxed);
                    if (slot >= scheduledSuites.size()) {
                        return;
                    }
                    executeSuite(scheduledSuites[slot]);
                }
            });
        }
    }
    std::printf("CPU %.*s | %zu suites, %zu checks, %d failures | %.3f s\n", static_cast<int>(group.size()),
                group.data(), scheduledSuites.size(), checks.load(), failures.load(),
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    return failures == 0 ? 0 : 1;
} catch (const std::exception& error) {
    std::fprintf(stderr, "Simulation tests threw an unexpected exception: %s\n", error.what());
    return 1;
}
