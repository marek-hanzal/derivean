// Cohesive CPU test registry and group selector (279 lines): keeps every check assigned to its group exactly once.
#include "SimulationTestSupport.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <exception>
#include <string_view>
#include <vector>

namespace derivean::simulation::test {
int runAstronomyCalendarAndBoundaryTests();
int runAstronomyOrbitalAndTidalSpinTests();
int runChebyshevWarmStartBenchmarkTests();
int runChebyshevWarmStartTests();
int runColumnAeolianAndEntryCoreTests();
int runColumnAeolianAndEntryIntegrationTests();
int runColumnAtmosphereCoreTests();
int runColumnAtmosphereIntegrationTests();
int runColumnAtmosphereSecularTests();
int runColumnBiogenicReefCoreTests();
int runColumnBiogenicReefIntegrationTests();
int runColumnBiosphereCoreTests();
int runColumnBiosphereIntegrationTests();
int runColumnBiosphereSecularTests();
int runColumnBioticGeomorphologyTests();
int runColumnClimateCoreTests();
int runColumnErosionCoreTests();
int runColumnErosionIntegrationTests();
int runColumnErosionSecularTests();
int runColumnGeodynamicsAuditTests();
int runColumnGeodynamicsCalibrationCoreTests();
int runColumnGeodynamicsCalibrationSecularTests();
int runColumnHydrosphereCoreTests();
int runColumnHydrosphereIntegrationTests();
int runColumnImpactsTests();
int runColumnLatentVolatilesFlexureCoreTests();
int runColumnMantleAndPlatePhysicsCoreTests();
int runColumnMantleConvectionLockInCoreTests();
int runColumnMetallicCoreSegregationCoreTests();
int runColumnMetallicCoreSegregationIntegrationTests();
int runColumnStratigraphyCoreTests();
int runColumnStratigraphyIntegrationTests();
int runColumnStratigraphySecularTests();
int runColumnSubductionOrogenyCoreTests();
int runColumnThermalCoreTests();
int runColumnThermalIntegrationTests();
int runCrustalSpreadingAndPassiveMarginCoreTests();
int runDayTimeContinuityTests();
int runDecompressionLidCutoffAndShearHealingCoreTests();
int runEclipseAstronomyTests();
int runGeographicCoordinatesTests();
int runHistoryCoreTests();
int runLocalTimeSteppingActiveSetCoreTests();
int runLocalTimeSteppingActiveSetIntegrationTests();
int runLoopFusionStructureOfArraysHighwayBenchmarkTests();
int runLoopFusionStructureOfArraysHighwayCoreTests();
int runLunarAstronomyTests();
int runMaterialPropertiesTests();
int runOceanWaveGpuFieldCoreTests();
int runOceanWindWaveCoreTests();
int runOceanWindWaveIntegrationTests();
int runOperatorSplittingAndFlexureLifecycleCoreTests();
int runOperatorSplittingAndFlexureLifecycleIntegrationTests();
int runPlanetBalanceAndScreeningTests();
int runPlanetColumnsCoreTests();
int runPlanetColumnsSecularTests();
int runRockCycleAndGlacialCoreTests();
int runRockCycleAndGlacialIntegrationTests();
int runSampleTimeTests();
int runSignedClockOffsetContinuityTests();
int runSimulationClockRolloverContinuityTests();
int runSimulationClockTickAndToleranceTests();
int runSolarCoronaTests();
int runSoftwarePrefetchAndCacheCoreTests();
int runSolarOrbitTests();
int runSolarSystemEphemerisTests();
int runSurfaceFlowCoreTests();
int runSynchronousTidalSpinTests();
int runThermodynamicsTests();
int runTidalClampedFloorContinuityTests();
int runTidalDeepEpochPrecisionTests();
int runTidalRotationIntegralTests();
int runVoronoiSphereTests();

using TestFunction = int (*)();

struct SimulationTestSuite {
    const char* name;
    TestFunction core = nullptr;
    TestFunction integration = nullptr;
    bool explicitOnly = false;
};

constexpr SimulationTestSuite simulationTestSuites[]{
    {.name = "astronomy", .core = runSolarSystemEphemerisTests},
    {.name = "astronomyCalendarBoundary", .integration = runAstronomyCalendarAndBoundaryTests},
    {.name = "astronomyOrbitalTidalSpin", .core = runAstronomyOrbitalAndTidalSpinTests},
    {.name = "chebyshevWarmStart", .core = runChebyshevWarmStartTests},
    {.name = "chebyshevWarmStartBenchmark", .integration = runChebyshevWarmStartBenchmarkTests, .explicitOnly = true},
    {.name = "columnAeolianAndEntry",
     .core = runColumnAeolianAndEntryCoreTests,
     .integration = runColumnAeolianAndEntryIntegrationTests},
    {.name = "columnAtmosphere",
     .core = runColumnAtmosphereCoreTests,
     .integration = runColumnAtmosphereIntegrationTests},
    {.name = "columnAtmosphereSecular", .integration = runColumnAtmosphereSecularTests, .explicitOnly = true},
    {.name = "columnBiogenicReefs",
     .core = runColumnBiogenicReefCoreTests,
     .integration = runColumnBiogenicReefIntegrationTests},
    {.name = "columnBiosphere", .core = runColumnBiosphereCoreTests, .integration = runColumnBiosphereIntegrationTests},
    {.name = "columnBiosphereSecular", .integration = runColumnBiosphereSecularTests, .explicitOnly = true},
    {.name = "columnBioticGeomorphology", .core = runColumnBioticGeomorphologyTests},
    {.name = "columnClimate", .core = runColumnClimateCoreTests},
    {.name = "columnErosion", .core = runColumnErosionCoreTests, .integration = runColumnErosionIntegrationTests},
    {.name = "columnErosionSecular", .integration = runColumnErosionSecularTests, .explicitOnly = true},
    {.name = "columnGeodynamicsAudit", .core = runColumnGeodynamicsAuditTests},
    {.name = "columnGeodynamicsCalibration", .core = runColumnGeodynamicsCalibrationCoreTests},
    {.name = "columnGeodynamicsCalibrationSecular",
     .integration = runColumnGeodynamicsCalibrationSecularTests,
     .explicitOnly = true},
    {.name = "columnHydrosphere",
     .core = runColumnHydrosphereCoreTests,
     .integration = runColumnHydrosphereIntegrationTests},
    {.name = "columnImpacts", .core = runColumnImpactsTests},
    {.name = "columnLatentVolatilesFlexure", .core = runColumnLatentVolatilesFlexureCoreTests},
    {.name = "columnMantleAndPlatePhysics", .core = runColumnMantleAndPlatePhysicsCoreTests},
    {.name = "columnMantleConvectionLockIn", .core = runColumnMantleConvectionLockInCoreTests},
    {.name = "columnMetallicCoreSegregation",
     .core = runColumnMetallicCoreSegregationCoreTests,
     .integration = runColumnMetallicCoreSegregationIntegrationTests},
    {.name = "columnStratigraphy",
     .core = runColumnStratigraphyCoreTests,
     .integration = runColumnStratigraphyIntegrationTests},
    {.name = "columnStratigraphySecular", .integration = runColumnStratigraphySecularTests, .explicitOnly = true},
    {.name = "columnSubductionOrogeny", .core = runColumnSubductionOrogenyCoreTests},
    {.name = "columnThermal", .core = runColumnThermalCoreTests, .integration = runColumnThermalIntegrationTests},
    {.name = "crustalSpreadingAndPassiveMargins", .core = runCrustalSpreadingAndPassiveMarginCoreTests},
    {.name = "dayTimeContinuity", .integration = runDayTimeContinuityTests},
    {.name = "decompressionLidCutoffAndShearHealing", .core = runDecompressionLidCutoffAndShearHealingCoreTests},
    {.name = "eclipseAstronomy", .integration = runEclipseAstronomyTests},
    {.name = "geographicCoordinates", .core = runGeographicCoordinatesTests},
    {.name = "historyCore", .core = runHistoryCoreTests},
    {.name = "localTimeSteppingActiveSet",
     .core = runLocalTimeSteppingActiveSetCoreTests,
     .integration = runLocalTimeSteppingActiveSetIntegrationTests},
    {.name = "loopFusionStructureOfArraysHighway", .core = runLoopFusionStructureOfArraysHighwayCoreTests},
    {.name = "loopFusionStructureOfArraysHighwayBenchmark",
     .integration = runLoopFusionStructureOfArraysHighwayBenchmarkTests,
     .explicitOnly = true},
    {.name = "lunarAstronomy", .integration = runLunarAstronomyTests},
    {.name = "materialProperties", .core = runMaterialPropertiesTests},
    {.name = "oceanWaveGpuField", .core = runOceanWaveGpuFieldCoreTests},
    {.name = "oceanWindWaves", .core = runOceanWindWaveCoreTests, .integration = runOceanWindWaveIntegrationTests},
    {.name = "operatorSplittingAndFlexureLifecycle",
     .core = runOperatorSplittingAndFlexureLifecycleCoreTests,
     .integration = runOperatorSplittingAndFlexureLifecycleIntegrationTests},
    {.name = "planetBalanceAndScreening", .core = runPlanetBalanceAndScreeningTests},
    {.name = "planetColumns", .core = runPlanetColumnsCoreTests},
    {.name = "planetColumnsSecular", .integration = runPlanetColumnsSecularTests, .explicitOnly = true},
    {.name = "rockCycleAndGlacial",
     .core = runRockCycleAndGlacialCoreTests,
     .integration = runRockCycleAndGlacialIntegrationTests},
    {.name = "sampleTime", .core = runSampleTimeTests},
    {.name = "signedClockOffsetContinuity", .core = runSignedClockOffsetContinuityTests},
    {.name = "simulationClockRolloverContinuity", .core = runSimulationClockRolloverContinuityTests},
    {.name = "simulationClockTickTolerance", .core = runSimulationClockTickAndToleranceTests},
    {.name = "solarCorona", .core = runSolarCoronaTests},
    {.name = "softwarePrefetchAndCache", .core = runSoftwarePrefetchAndCacheCoreTests},
    {.name = "solarOrbit", .core = runSolarOrbitTests},
    {.name = "surfaceFlow", .core = runSurfaceFlowCoreTests},
    {.name = "synchronousTidalSpin", .core = runSynchronousTidalSpinTests},
    {.name = "thermodynamics", .core = runThermodynamicsTests},
    {.name = "tidalClampedFloorContinuity", .core = runTidalClampedFloorContinuityTests},
    {.name = "tidalDeepEpochPrecision", .core = runTidalDeepEpochPrecisionTests},
    {.name = "tidalRotationIntegral", .core = runTidalRotationIntegralTests},
    {.name = "voronoiSphere", .core = runVoronoiSphereTests},
};

} // namespace derivean::simulation::test

namespace {

enum class TestGroup { All, Core, Integration };

struct ScheduledTest {
    const char* name;
    derivean::simulation::test::TestFunction function;
};

} // namespace

int main(int argumentCount, char* arguments[]) try {
    TestGroup selectedGroup = TestGroup::All;
    std::vector<std::string_view> selectedSuites;
    bool verbose = false;
    bool progress = false;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        const std::string_view argument = arguments[argumentIndex];
        if (argument == "--group" && argumentIndex + 1 < argumentCount) {
            const std::string_view groupName = arguments[++argumentIndex];
            if (groupName == "core") {
                selectedGroup = TestGroup::Core;
            } else if (groupName == "integration") {
                selectedGroup = TestGroup::Integration;
            }
        } else if (argument == "--only" && argumentIndex + 1 < argumentCount) {
            selectedSuites.emplace_back(arguments[++argumentIndex]);
        } else if (argument == "--verbose") {
            verbose = true;
        } else if (argument == "--progress") {
            progress = true;
        }
    }

    std::vector<ScheduledTest> scheduled;
    for (const auto& suite : derivean::simulation::test::simulationTestSuites) {
        const bool explicitlySelected =
            std::ranges::find(selectedSuites, std::string_view(suite.name)) != selectedSuites.end();
        if (!selectedSuites.empty() && !explicitlySelected) {
            continue;
        }
        if (suite.explicitOnly && !explicitlySelected) {
            continue;
        }
        if ((selectedGroup == TestGroup::All || selectedGroup == TestGroup::Core) && suite.core != nullptr) {
            scheduled.push_back({suite.name, suite.core});
        }
        if ((selectedGroup == TestGroup::All || selectedGroup == TestGroup::Integration) &&
            suite.integration != nullptr) {
            scheduled.push_back({suite.name, suite.integration});
        }
    }

    const auto startedAt = std::chrono::steady_clock::now();
    std::atomic<int> totalFailures{0};
    for (std::size_t suiteIndex = 0U; suiteIndex < scheduled.size(); ++suiteIndex) {
        const auto& item = scheduled[suiteIndex];
        if (progress) {
            std::printf("[%zu/%zu] RUN  %s\n", suiteIndex + 1U, scheduled.size(), item.name);
            std::fflush(stdout);
        }
        derivean::simulation::test::currentTest = {
            .executable = arguments[0],
            .suiteName = item.name,
            .groupArguments = "",
            .verbose = verbose,
            .checks = 0U,
        };
        const auto suiteStartedAt = std::chrono::steady_clock::now();
        int suiteFailures = 0;
        try {
            suiteFailures = item.function();
        } catch (const std::exception& failure) {
            std::fprintf(stderr, "FAIL %s: uncaught exception: %s\n", item.name, failure.what());
            suiteFailures = 1;
        }
        const double suiteElapsedSeconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - suiteStartedAt).count();
        if (suiteFailures != 0) {
            std::fprintf(stderr, "FAIL %s (%d failures, %.3f s)\n", item.name, suiteFailures, suiteElapsedSeconds);
            std::fflush(stderr);
            totalFailures += suiteFailures;
        } else if (progress) {
            std::printf("[%zu/%zu] PASS %s (%.3f s)\n", suiteIndex + 1U, scheduled.size(), item.name,
                        suiteElapsedSeconds);
            std::fflush(stdout);
        } else if (verbose) {
            std::printf("PASS %s\n", item.name);
        }
    }
    const double elapsedSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - startedAt).count();
    std::printf("Simulation tests: %zu suites, %d failures (%.3f s)\n", scheduled.size(), totalFailures.load(),
                elapsedSeconds);
    return totalFailures.load() == 0 ? 0 : 1;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "Simulation tests fatal error: %s\n", failure.what());
    return 1;
} catch (...) {
    std::fprintf(stderr, "Simulation tests fatal unknown error\n");
    return 1;
}
