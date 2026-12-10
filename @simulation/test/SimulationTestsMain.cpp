#include "MixtureCoolingTests.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <exception>
#include <string_view>
#include <vector>

namespace derivean::simulation::test {
int runVoronoiSphereGridTests();
int runGeographicCoordinatesTests();
int runMaterialPropertiesTests();
int runRadiogenicAndPhaseEquilibriumTests();
int runPlanetConservationAndEonTests();
int runSecularThermalThermodynamicsUnitTests();
int runSecularThermalVelocityAndSkinUnitTests();
int runSecularThermalAdvectionAndConductionUnitTests();
int runSecularThermalDiffusionAndMixingUnitTests();
int runSecularThermalCanonicalTests();
int runSecularThermalAtomicityTests();
int runSecularThermalTimelineTests();
int runSecularThermalValidationTests();
int runTectonicPlatesTests();
int runPostImpactInitialStateTests();
int runPostImpactCoolingTests();
int runPostImpactConvectionTests();
int runPostImpactPlanetCoolingTests();
int runPostImpactConvectiveFaceTests();
int runPostImpactCoveredMeltFlowTests();
int runPostImpactMeltCoolingTests();
int runCoolingScheduleTests();
int runCoupledShearTests();
int runPostImpactLidNeighborTests();
int runThermoelasticStripTests();
int runDampedOscillatorTests();
int runAstronomyCalendarAndBoundaryTests();
int runAstronomyOrbitalAndTidalSpinTests();
int runAstronomySolarArcAndJumpScheduleTests();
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
    {"radiogenicAndPhaseEquilibrium", derivean::simulation::test::runRadiogenicAndPhaseEquilibriumTests},
    {"planetConservationAndEon", derivean::simulation::test::runPlanetConservationAndEonTests},
    {"secularThermalThermodynamics", derivean::simulation::test::runSecularThermalThermodynamicsUnitTests},
    {"secularThermalVelocitySkin", derivean::simulation::test::runSecularThermalVelocityAndSkinUnitTests},
    {"secularThermalAdvectionConduction", derivean::simulation::test::runSecularThermalAdvectionAndConductionUnitTests},
    {"secularThermalDiffusionMixing", derivean::simulation::test::runSecularThermalDiffusionAndMixingUnitTests},
    {"secularThermalCanonical", derivean::simulation::test::runSecularThermalCanonicalTests},
    {"secularThermalAtomicity", derivean::simulation::test::runSecularThermalAtomicityTests},
    {"secularThermalTimeline", derivean::simulation::test::runSecularThermalTimelineTests},
    {"secularThermalValidation", derivean::simulation::test::runSecularThermalValidationTests},
    {"tectonicPlates", derivean::simulation::test::runTectonicPlatesTests},
    {"mixtureCooling", derivean::simulation::test::runMixtureCoolingTests},
    {"postImpactInitialState", derivean::simulation::test::runPostImpactInitialStateTests},
    {"postImpactCooling", derivean::simulation::test::runPostImpactCoolingTests},
    {"postImpactConvection", derivean::simulation::test::runPostImpactConvectionTests},
    {"postImpactPlanetCooling", derivean::simulation::test::runPostImpactPlanetCoolingTests},
    {"postImpactConvectiveFace", derivean::simulation::test::runPostImpactConvectiveFaceTests},
    {"postImpactCoveredMeltFlow", derivean::simulation::test::runPostImpactCoveredMeltFlowTests},
    {"postImpactMeltCooling", derivean::simulation::test::runPostImpactMeltCoolingTests},
    {"coolingSchedule", derivean::simulation::test::runCoolingScheduleTests},
    {"coupledShear", derivean::simulation::test::runCoupledShearTests},
    {"postImpactLidNeighbor", derivean::simulation::test::runPostImpactLidNeighborTests},
    {"thermoelasticStrip", derivean::simulation::test::runThermoelasticStripTests},
    {"dampedOscillator", derivean::simulation::test::runDampedOscillatorTests},
    {"astronomyCalendarBoundary", derivean::simulation::test::runAstronomyCalendarAndBoundaryTests},
    {"astronomyOrbitalTidalSpin", derivean::simulation::test::runAstronomyOrbitalAndTidalSpinTests},
    {"astronomySolarArcJumps", derivean::simulation::test::runAstronomySolarArcAndJumpScheduleTests},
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

    int failureCount = 0;
    const auto suiteStart = std::chrono::steady_clock::now();
    for (const SimulationTestSuite& suite : simulationTestSuites) {
        if (!selectedSuites.empty() &&
            std::ranges::find(selectedSuites, std::string_view{suite.name}) == selectedSuites.end()) {
            continue;
        }
        const auto start = std::chrono::steady_clock::now();
        const int suiteFailures = suite.run();
        const double elapsedSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::printf("[test-sim] timing %-34s = %5.2fs (%s)\n", suite.name, elapsedSeconds,
                    suiteFailures == 0 ? "PASS" : "FAIL");
        failureCount += suiteFailures;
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
