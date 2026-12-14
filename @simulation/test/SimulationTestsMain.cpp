// 286 lines. Keep CPU registrations and their group selection together to assign each check exactly once.
#include "SimulationTestSupport.hpp"
#include "initial-reference/InitialReferenceTests.hpp"
#include "isentropic/IsentropicTests.hpp"
#include "thermal-limits/ThermalLimitsTests.hpp"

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
int runEclipseAstronomyTests();
int runForsteriteTests();
int runGeographicCoordinatesTests();
int runGraphRejectionTests();
int runGravityFieldTests();
int runGravityInteractionTests();
int runGravityKernelTests();
int runGravityNearTests();
int runGravityReferenceTests();
int runGravitySpheresTests();
int runGravityTreeTests();
int runHydrostaticAnalyticalTests();
int runHydrostaticMaterialTests();
int runHydrostaticReferenceTests();
int runHydrostaticRejectionTests();
int runHydrostaticResolutionTests();
int runHydrostaticSpatialTests();
int runHydrostaticSpatialStudy();
int runHydrostaticThermalTests();
int runHydrostaticVolumeTests();
int runInitialCoverageTests();
int runInitialInventoryTests();
int runInitialPlanetTests();
int runInsolationTests();
int runIntervalTests();
int runIronTests();
int runLunarAstronomyTests();
int runOwnershipTests();
int runSpatialIndexTests();
int runSpatialThermalTests();
int runSpatialThermalAffineTests();
int runSectionPartitionTests();
int runSectionInterfaceTests();
int runSectionJunctionTests();
int runVoxelQueryTests();
int runSectionPlaneTests();
int runSectionStackTests();
int runSectionGapTests();
int runInclinedLayerTests();
int runNarrowVolumeTests();
int runMatterTests();
int runMaterialGeometryTests();
int runMaterialPropertiesTests();
int runMixingExchangeTests();
int runMixingExchangeIntegrationTests();
int runMixingMaterialTests();
int runMixingRegionsTests();
int runMixtureTests();
int runMotionBalanceTests();
int runMotionGravityTests();
int runMotionMaterialTests();
int runPhysicalTransferTests();
int runPlanetChronologyTests();
int runSampleTimeTests();
int runSignedClockOffsetContinuityTests();
int runSilicateThermalTests();
int runSimulationClockRolloverContinuityTests();
int runSimulationClockTickAndToleranceTests();
int runSolarCoronaTests();
int runSolarOrbitTests();
int runSurfaceProjectionTests();
int runSurfaceRayTests();
int runSynchronousTidalSpinTests();
int runTidalClampedFloorContinuityTests();
int runTidalDeepEpochPrecisionTests();
int runTidalRotationIntegralTests();

using TestFunction = int (*)();

struct SimulationTestSuite {
    const char* name;
    TestFunction core = nullptr;
    TestFunction integration = nullptr;
    bool explicitOnly = false;
};

constexpr SimulationTestSuite simulationTestSuites[]{
    {.name = "astronomyCalendarBoundary", .integration = runAstronomyCalendarAndBoundaryTests},
    {.name = "astronomyOrbitalTidalSpin", .core = runAstronomyOrbitalAndTidalSpinTests},
    {.name = "calculationGraph", .core = runCalculationGraphTests},
    {.name = "eclipseAstronomy", .integration = runEclipseAstronomyTests},
    {.name = "forsterite", .core = runForsteriteTests},
    {.name = "geographicCoordinates", .core = runGeographicCoordinatesTests},
    {.name = "graphRejection", .core = runGraphRejectionTests},
    {.name = "gravityField", .core = runGravityFieldTests},
    {.name = "gravityInteraction", .core = runGravityInteractionTests},
    {.name = "gravityKernel", .core = runGravityKernelTests},
    {.name = "gravityNear", .integration = runGravityNearTests},
    {.name = "gravityReference", .integration = runGravityReferenceTests},
    {.name = "gravitySpheres", .integration = runGravitySpheresTests},
    {.name = "gravityTree", .integration = runGravityTreeTests},
    {.name = "hydrostaticAnalytical", .core = runHydrostaticAnalyticalTests},
    {.name = "hydrostaticMaterial", .core = runHydrostaticMaterialTests},
    {.name = "hydrostaticReference", .core = runHydrostaticReferenceTests},
    {.name = "hydrostaticRejection", .integration = runHydrostaticRejectionTests},
    {.name = "hydrostaticResolution", .integration = runHydrostaticResolutionTests},
    {.name = "hydrostaticSpatial", .integration = runHydrostaticSpatialTests},
    {.name = "hydrostaticSpatialStudy", .integration = runHydrostaticSpatialStudy, .explicitOnly = true},
    {.name = "hydrostaticThermal", .integration = runHydrostaticThermalTests},
    {.name = "hydrostaticVolume", .integration = runHydrostaticVolumeTests},
    {.name = "initialCoverage", .integration = runInitialCoverageTests},
    {.name = "initialPlanet", .core = runInitialInventoryTests, .integration = runInitialPlanetTests},
    {.name = "initialReference", .integration = runInitialReferenceTests, .explicitOnly = true},
    {.name = "isentropic", .core = runIsentropicTests},
    {.name = "insolation", .core = runInsolationTests},
    {.name = "intervals", .core = runIntervalTests},
    {.name = "iron", .core = runIronTests},
    {.name = "lunarAstronomy", .integration = runLunarAstronomyTests},
    {.name = "matterOwnership", .integration = runOwnershipTests},
    {.name = "spatialIndex", .integration = runSpatialIndexTests},
    {.name = "sectionInterface", .integration = runSectionInterfaceTests},
    {.name = "sectionJunction", .integration = runSectionJunctionTests},
    {.name = "voxelQuery", .integration = runVoxelQueryTests},
    {.name = "sectionPlane", .integration = runSectionPlaneTests},
    {.name = "sectionStack", .integration = runSectionStackTests},
    {.name = "sectionGap", .integration = runSectionGapTests},
    {.name = "sectionPartition", .integration = runSectionPartitionTests},
    {.name = "inclinedLayer", .integration = runInclinedLayerTests},
    {.name = "narrowVolume", .integration = runNarrowVolumeTests},
    {.name = "matter", .integration = runMatterTests},
    {.name = "materialGeometry", .core = runMaterialGeometryTests},
    {.name = "materialProperties", .core = runMaterialPropertiesTests},
    {.name = "mixingExchange", .core = runMixingExchangeTests, .integration = runMixingExchangeIntegrationTests},
    {.name = "mixingMaterial", .integration = runMixingMaterialTests},
    {.name = "mixingRegions", .core = runMixingRegionsTests},
    {.name = "mixture", .core = runMixtureTests},
    {.name = "motionBalance", .core = runMotionBalanceTests},
    {.name = "motionGravity", .core = runMotionGravityTests},
    {.name = "motionMaterial", .core = runMotionMaterialTests},
    {.name = "physicalTransfer", .core = runPhysicalTransferTests},
    {.name = "planetChronology", .core = runPlanetChronologyTests},
    {.name = "sampleTime", .core = runSampleTimeTests},
    {.name = "signedClockOffsetContinuity", .core = runSignedClockOffsetContinuityTests},
    {.name = "silicateThermal", .core = runSilicateThermalTests},
    {.name = "simulationClockRollover", .core = runSimulationClockRolloverContinuityTests},
    {.name = "simulationClockTicks", .core = runSimulationClockTickAndToleranceTests},
    {.name = "solarCorona", .core = runSolarCoronaTests},
    {.name = "solarOrbit", .integration = runSolarOrbitTests},
    {.name = "spatialThermal", .core = runSpatialThermalTests, .integration = runSpatialThermalAffineTests},
    {.name = "surfaceHeight", .core = runSurfaceRayTests, .integration = runSurfaceProjectionTests},
    {.name = "synchronousTidalSpin", .core = runSynchronousTidalSpinTests},
    {.name = "thermalLimits", .integration = runThermalLimitsTests},
    {.name = "tidalClampedFloor", .core = runTidalClampedFloorContinuityTests},
    {.name = "tidalDeepEpochPrecision", .core = runTidalDeepEpochPrecisionTests},
    {.name = "tidalRotationIntegral", .core = runTidalRotationIntegralTests},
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
        if (suite.explicitOnly && requestedNames.empty()) {
            continue;
        }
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
