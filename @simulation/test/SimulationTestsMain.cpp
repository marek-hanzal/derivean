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
int runVoronoiSphereGridTests();
int runGeographicCoordinatesTests();
int runMaterialPropertiesTests();
int runRadiogenicHeatingTests();
int runPlanetChronologyTests();
int runSecularThermalThermodynamicsUnitTests();
int runSecularThermalVelocityAndSkinUnitTests();
int runSecularThermalAdvectionAndConductionUnitTests();
int runSecularThermalDiffusionAndMixingUnitTests();
int runSecularThermalCanonicalTests();
int runSecularThermalCanonicalTimelineTests();
int runSecularThermalAtomicityTests();
int runSecularThermalTimelineTests();
int runSecularThermalValidationTests();
int runTectonicPlatesTests();
int runCrustEvolutionTests();
int runPlanetaryIsostasyTests();
int runAstronomyCalendarAndBoundaryTests();
int runAstronomyOrbitalAndTidalSpinTests();
int runTidalRotationIntegralTests();
int runTidalDeepEpochPrecisionTests();
int runTidalClampedFloorContinuityTests();
int runSimulationClockTickAndToleranceTests();
int runHotspotPlumeRootTests();
int runSimulationWakeReplayTests();
int runConcurrentPhaseExchangeTests();
int runCrustExchangeAccuracyTests();
int runSimulationClockRolloverContinuityTests();
int runSignedClockOffsetContinuityTests();
int runLunarAstronomyTests();
int runSolarCoronaTests();
int runSynchronousTidalSpinTests();
int runCrustStepSensitivityTests();
int runProductionCrustStepSensitivityTests();
int runEarlyCrustConvergenceTests();
int runMechanicalOnsetConvergenceTests();
int runTectonicPlatesTimelineTests();
int runCrustEvolutionTimelineTests();
int runPlanetaryIsostasyTimelineTests();

using TestFunction = int (*)();

struct SimulationTestSuite {
    const char* name;
    TestFunction core = nullptr;
    TestFunction integration = nullptr;
    TestFunction extended = nullptr;
};

// Schedule long histories first. Unfiltered --only runs every registered part of the named suite.
constexpr SimulationTestSuite simulationTestSuites[]{
    {.name = "secularThermalTimeline", .extended = runSecularThermalTimelineTests},
    {.name = "secularThermalValidation", .extended = runSecularThermalValidationTests},
    {.name = "tectonicPlates", .core = runTectonicPlatesTests, .extended = runTectonicPlatesTimelineTests},
    {.name = "crustEvolution", .core = runCrustEvolutionTests, .extended = runCrustEvolutionTimelineTests},
    {.name = "planetaryIsostasy", .core = runPlanetaryIsostasyTests, .extended = runPlanetaryIsostasyTimelineTests},
    {.name = "secularThermalCanonical",
     .integration = runSecularThermalCanonicalTests,
     .extended = runSecularThermalCanonicalTimelineTests},
    {.name = "secularThermalAtomicity", .integration = runSecularThermalAtomicityTests},
    {.name = "crustStepSensitivity",
     .core = runHotspotPlumeRootTests,
     .integration = runCrustStepSensitivityTests,
     .extended = runProductionCrustStepSensitivityTests},
    {.name = "crustFromOrigin", .extended = runEarlyCrustConvergenceTests},
    {.name = "mechanicalOnset", .extended = runMechanicalOnsetConvergenceTests},
    {.name = "crustExchangeAccuracy",
     .core = runConcurrentPhaseExchangeTests,
     .integration = runCrustExchangeAccuracyTests},
    {.name = "simulationWake", .integration = runSimulationWakeReplayTests},
    {.name = "voronoiSphereGrid", .core = runVoronoiSphereGridTests},
    {.name = "geographicCoordinates", .core = runGeographicCoordinatesTests},
    {.name = "materialProperties", .core = runMaterialPropertiesTests},
    {.name = "radiogenicHeating", .core = runRadiogenicHeatingTests},
    {.name = "planetChronology", .core = runPlanetChronologyTests},
    {.name = "secularThermalThermodynamics", .core = runSecularThermalThermodynamicsUnitTests},
    {.name = "secularThermalVelocitySkin", .core = runSecularThermalVelocityAndSkinUnitTests},
    {.name = "secularThermalAdvectionConduction", .core = runSecularThermalAdvectionAndConductionUnitTests},
    {.name = "secularThermalDiffusionMixing", .core = runSecularThermalDiffusionAndMixingUnitTests},
    {.name = "astronomyCalendarBoundary", .core = runAstronomyCalendarAndBoundaryTests},
    {.name = "astronomyOrbitalTidalSpin", .core = runAstronomyOrbitalAndTidalSpinTests},
    {.name = "tidalRotationIntegral", .core = runTidalRotationIntegralTests},
    {.name = "tidalDeepEpochPrecision", .core = runTidalDeepEpochPrecisionTests},
    {.name = "tidalClampedFloor", .core = runTidalClampedFloorContinuityTests},
    {.name = "simulationClockTicks", .core = runSimulationClockTickAndToleranceTests},
    {.name = "simulationClockRollover", .core = runSimulationClockRolloverContinuityTests},
    {.name = "signedClockOffsetContinuity", .core = runSignedClockOffsetContinuityTests},
    {.name = "lunarAstronomy", .core = runLunarAstronomyTests},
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
            suite.integration = suite.extended = nullptr;
        } else if (group == "integration") {
            suite.core = suite.extended = nullptr;
        }
        if (suite.core || suite.integration || suite.extended) {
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
        for (const auto run : {suite.core, suite.integration, suite.extended}) {
            if (!run) {
                continue;
            }
            currentTest.groupArguments = run == suite.core          ? "--group core "
                                         : run == suite.integration ? "--group integration "
                                                                    : "";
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
