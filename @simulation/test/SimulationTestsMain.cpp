// Keep CPU registrations and their group selection together to assign each check exactly once.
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
int runAstronomyCalendarAndBoundaryTests();
int runAstronomyOrbitalAndTidalSpinTests();
int runCalculationGraphTests();
int runColumnMatterTests();
int runContinentCycleTests();
int runConvectionTectonicsHistoryBenchmark();
int runCrustalImpactsCoreTests();
int runCrustalSurfaceBenchmarkTests();
int runCrustalSurfaceCoreTests();
int runCrustalSurfaceIntegrationTests();
int runCrustalTectonicsCoreTests();
int runCrustalTectonicsIntegrationTests();
int runEclipseAstronomyTests();
int runGeographicCoordinatesTests();
int runGraphRejectionTests();
int runGravityFieldTests();
int runGravityTreeTests();
int runHistoryCoreTests();
int runInsolationTests();
int runIntervalTests();
int runLighthouseAcceptanceTests();
int runLighthouseLongSuite();
int runLighthouseShortSuite();
int runLunarAstronomyTests();
int runMantleConvectionCoreTests();
int runMaterialPropertiesTests();
int runPhysicalTransferTests();
int runPlanetChronologyTests();
int runPlanetInitializationTests();
int runRadialMechanicsCoreTests();
int runRadialMechanicsHistoryBenchmark();
int runRadialMechanicsIntegrationTests();
int runSampleTimeTests();
int runSeed42TectonicDiagnosticBenchmark();
int runSignedClockOffsetContinuityTests();
int runSimulationClockRolloverContinuityTests();
int runSimulationClockTickAndToleranceTests();
int runSolarCoronaTests();
int runSolarOrbitTests();
int runSolarSystemEphemerisTests();
int runSphereBvhTests();
int runSurfaceFlowCoreTests();
int runSurfaceFlowIntegrationTests();
int runSynchronousTidalSpinTests();
int runThermalEvolutionCoreTests();
int runThermalEvolutionHistoryBenchmark();
int runThermalEvolutionIntegrationTests();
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
    {.name = "calculationGraph", .core = runCalculationGraphTests},
    {.name = "columnMatter", .core = runColumnMatterTests},
    {.name = "continentCycle", .core = runContinentCycleTests},
    {.name = "convectionTectonicsHistory", .integration = runConvectionTectonicsHistoryBenchmark, .explicitOnly = true},
    {.name = "crustalImpacts", .core = runCrustalImpactsCoreTests},
    {.name = "crustalSurface", .core = runCrustalSurfaceCoreTests, .integration = runCrustalSurfaceIntegrationTests},
    {.name = "crustalSurfaceBenchmark", .integration = runCrustalSurfaceBenchmarkTests, .explicitOnly = true},
    {.name = "crustalTectonics",
     .core = runCrustalTectonicsCoreTests,
     .integration = runCrustalTectonicsIntegrationTests},
    {.name = "eclipseAstronomy", .integration = runEclipseAstronomyTests},
    {.name = "geographicCoordinates", .core = runGeographicCoordinatesTests},
    {.name = "graphRejection", .core = runGraphRejectionTests},
    {.name = "gravityField", .core = runGravityFieldTests},
    {.name = "gravityTree", .core = runGravityTreeTests},
    {.name = "historyCore", .core = runHistoryCoreTests},
    {.name = "insolation", .core = runInsolationTests},
    {.name = "interval", .core = runIntervalTests},
    {.name = "lighthouseAcceptance", .core = runLighthouseAcceptanceTests},
    {.name = "lighthouseLong", .integration = runLighthouseLongSuite, .explicitOnly = true},
    {.name = "lighthouseShort", .integration = runLighthouseShortSuite, .explicitOnly = true},
    {.name = "lunarAstronomy", .integration = runLunarAstronomyTests},
    {.name = "mantleConvection", .core = runMantleConvectionCoreTests},
    {.name = "materialProperties", .core = runMaterialPropertiesTests},
    {.name = "physicalTransfer", .core = runPhysicalTransferTests},
    {.name = "planetChronology", .core = runPlanetChronologyTests},
    {.name = "planetInitialization", .core = runPlanetInitializationTests},
    {.name = "radialMechanics", .core = runRadialMechanicsCoreTests, .integration = runRadialMechanicsIntegrationTests},
    {.name = "radialMechanicsHistory", .integration = runRadialMechanicsHistoryBenchmark, .explicitOnly = true},
    {.name = "sampleTime", .core = runSampleTimeTests},
    {.name = "seed42TectonicDiagnostic", .integration = runSeed42TectonicDiagnosticBenchmark, .explicitOnly = true},
    {.name = "signedClockOffsetContinuity", .core = runSignedClockOffsetContinuityTests},
    {.name = "simulationClockRolloverContinuity", .core = runSimulationClockRolloverContinuityTests},
    {.name = "simulationClockTickTolerance", .core = runSimulationClockTickAndToleranceTests},
    {.name = "solarCorona", .core = runSolarCoronaTests},
    {.name = "solarOrbit", .core = runSolarOrbitTests},
    {.name = "sphereBvh", .core = runSphereBvhTests},
    {.name = "surfaceFlow", .core = runSurfaceFlowCoreTests, .integration = runSurfaceFlowIntegrationTests},
    {.name = "synchronousTidalSpin", .core = runSynchronousTidalSpinTests},
    {.name = "thermalEvolution",
     .core = runThermalEvolutionCoreTests,
     .integration = runThermalEvolutionIntegrationTests},
    {.name = "thermalEvolutionHistory", .integration = runThermalEvolutionHistoryBenchmark, .explicitOnly = true},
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
    for (const auto& item : scheduled) {
        derivean::simulation::test::currentTest = {
            .executable = arguments[0],
            .suiteName = item.name,
            .groupArguments = "",
            .verbose = verbose,
            .checks = 0U,
        };
        int suiteFailures = 0;
        try {
            suiteFailures = item.function();
        } catch (const std::exception& failure) {
            std::fprintf(stderr, "FAIL %s: uncaught exception: %s\n", item.name, failure.what());
            suiteFailures = 1;
        }
        if (suiteFailures != 0) {
            std::fprintf(stderr, "FAIL %s (%d failures)\n", item.name, suiteFailures);
            totalFailures += suiteFailures;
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
