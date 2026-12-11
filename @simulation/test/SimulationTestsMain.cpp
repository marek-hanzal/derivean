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
int runSimulationClockRolloverContinuityTests();
int runSignedClockOffsetContinuityTests();
int runLunarAstronomyTests();
int runSolarCoronaTests();
int runSynchronousTidalSpinTests();
} // namespace derivean::simulation::test

namespace {

struct SimulationTestSuite {
    const char* name;
    int (*run)();
};

constexpr SimulationTestSuite simulationTestSuites[]{
    {"voronoiSphereGrid", derivean::simulation::test::runVoronoiSphereGridTests},
    {"geographicCoordinates", derivean::simulation::test::runGeographicCoordinatesTests},
    {"materialProperties", derivean::simulation::test::runMaterialPropertiesTests},
    {"radiogenicHeating", derivean::simulation::test::runRadiogenicHeatingTests},
    {"planetChronology", derivean::simulation::test::runPlanetChronologyTests},
    {"secularThermalThermodynamics", derivean::simulation::test::runSecularThermalThermodynamicsUnitTests},
    {"secularThermalVelocitySkin", derivean::simulation::test::runSecularThermalVelocityAndSkinUnitTests},
    {"secularThermalAdvectionConduction", derivean::simulation::test::runSecularThermalAdvectionAndConductionUnitTests},
    {"secularThermalDiffusionMixing", derivean::simulation::test::runSecularThermalDiffusionAndMixingUnitTests},
    {"secularThermalCanonical", derivean::simulation::test::runSecularThermalCanonicalTests},
    {"secularThermalAtomicity", derivean::simulation::test::runSecularThermalAtomicityTests},
    {"secularThermalTimeline", derivean::simulation::test::runSecularThermalTimelineTests},
    {"secularThermalValidation", derivean::simulation::test::runSecularThermalValidationTests},
    {"tectonicPlates", derivean::simulation::test::runTectonicPlatesTests},
    {"crustEvolution", derivean::simulation::test::runCrustEvolutionTests},
    {"planetaryIsostasy", derivean::simulation::test::runPlanetaryIsostasyTests},
    {"astronomyCalendarBoundary", derivean::simulation::test::runAstronomyCalendarAndBoundaryTests},
    {"astronomyOrbitalTidalSpin", derivean::simulation::test::runAstronomyOrbitalAndTidalSpinTests},
    {"tidalRotationIntegral", derivean::simulation::test::runTidalRotationIntegralTests},
    {"tidalDeepEpochPrecision", derivean::simulation::test::runTidalDeepEpochPrecisionTests},
    {"tidalClampedFloor", derivean::simulation::test::runTidalClampedFloorContinuityTests},
    {"simulationClockTicks", derivean::simulation::test::runSimulationClockTickAndToleranceTests},
    {"simulationClockRollover", derivean::simulation::test::runSimulationClockRolloverContinuityTests},
    {"signedClockOffsetContinuity", derivean::simulation::test::runSignedClockOffsetContinuityTests},
    {"lunarAstronomy", derivean::simulation::test::runLunarAstronomyTests},
    {"solarCorona", derivean::simulation::test::runSolarCoronaTests},
    {"synchronousTidalSpin", derivean::simulation::test::runSynchronousTidalSpinTests},
};

} // namespace

int main(int argumentCount, char* argumentValues[]) try {
    std::vector<std::string_view> selectedSuites;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        const std::string_view argument{argumentValues[argumentIndex]};
        if (argument == "--only" && argumentIndex + 1 < argumentCount) {
            selectedSuites.emplace_back(argumentValues[++argumentIndex]);
        } else {
            std::puts("Usage: simulation-tests [--only <suite> ...]");
            return 2;
        }
    }

    for (const std::string_view requestedName : selectedSuites) {
        const bool exists = std::ranges::any_of(simulationTestSuites, [&](const SimulationTestSuite& suite) {
            return requestedName == suite.name;
        });
        if (!exists) {
            std::fprintf(stderr, "Unknown simulation test suite: %.*s\n", static_cast<int>(requestedName.size()),
                         requestedName.data());
            return 2;
        }
    }

    struct SimulationSuiteExecution {
        std::size_t suiteIndex = 0U;
        int failures = 0;
        double elapsedSeconds = 0.0;
        std::exception_ptr caughtException{};
    };

    const auto executeSuite = [&](SimulationSuiteExecution& execution) noexcept {
        const auto start = std::chrono::steady_clock::now();
        try {
            execution.failures = simulationTestSuites[execution.suiteIndex].run();
        } catch (...) {
            execution.failures = 1;
            execution.caughtException = std::current_exception();
        }
        execution.elapsedSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    };

    // Schedule heavy planetary timeline suites first so parallel workers minimize tail latency.
    std::vector<SimulationSuiteExecution> scheduledSuites;
    const auto isHeavySuite = [](std::string_view name) {
        return name == "secularThermalTimeline" || name == "crustEvolution" || name == "tectonicPlates" ||
               name == "secularThermalValidation" || name == "secularThermalCanonical";
    };
    for (const bool heavyPass : {true, false}) {
        for (std::size_t index = 0U; index < std::size(simulationTestSuites); ++index) {
            const std::string_view suiteName{simulationTestSuites[index].name};
            if (isHeavySuite(suiteName) != heavyPass) {
                continue;
            }
            if (!selectedSuites.empty() && std::ranges::find(selectedSuites, suiteName) == selectedSuites.end()) {
                continue;
            }
            scheduledSuites.push_back({.suiteIndex = index});
        }
    }

    const auto suiteStart = std::chrono::steady_clock::now();
    const std::size_t hardwareThreads = std::max<std::size_t>(1U, std::thread::hardware_concurrency());
    const std::size_t workerCount =
        std::min<std::size_t>(scheduledSuites.size(), std::min<std::size_t>(hardwareThreads, 8U));
    std::atomic<std::size_t> nextWorkIndex{0U};
    if (workerCount <= 1U) {
        for (auto& execution : scheduledSuites) {
            executeSuite(execution);
        }
    } else {
        std::vector<std::jthread> workers;
        workers.reserve(workerCount);
        for (std::size_t workerIndex = 0U; workerIndex < workerCount; ++workerIndex) {
            workers.emplace_back([&] {
                while (true) {
                    const std::size_t slot = nextWorkIndex.fetch_add(1U, std::memory_order_relaxed);
                    if (slot >= scheduledSuites.size()) {
                        break;
                    }
                    executeSuite(scheduledSuites[slot]);
                }
            });
        }
    }

    int failureCount = 0;
    std::ranges::sort(scheduledSuites, {}, &SimulationSuiteExecution::suiteIndex);
    for (const auto& execution : scheduledSuites) {
        if (execution.caughtException) {
            try {
                std::rethrow_exception(execution.caughtException);
            } catch (const std::exception& error) {
                std::fprintf(stderr, "[test-sim] suite %s threw an unexpected exception: %s\n",
                             simulationTestSuites[execution.suiteIndex].name, error.what());
            } catch (...) {
                std::fprintf(stderr, "[test-sim] suite %s threw an unknown non-standard exception\n",
                             simulationTestSuites[execution.suiteIndex].name);
            }
        }
        std::printf("[test-sim] timing %-34s = %5.2fs (%s)\n", simulationTestSuites[execution.suiteIndex].name,
                    execution.elapsedSeconds, execution.failures == 0 ? "PASS" : "FAIL");
        failureCount += execution.failures;
    }
    const double totalElapsedSeconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - suiteStart).count();

    if (failureCount > 0) {
        std::fprintf(stderr, "Simulation tests FAILED with %d failure(s) in %.2fs.\n", failureCount,
                     totalElapsedSeconds);
        return 1;
    }
    std::printf("All simulation tests PASSED in %.2fs.\n", totalElapsedSeconds);
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr, "Simulation tests threw an unexpected exception: %s\n", error.what());
    return 1;
}
