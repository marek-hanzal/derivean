#include "MixtureCoolingTests.hpp"

#include <chrono>
#include <cstdio>

namespace derivean::simulation::test {
int runVoronoiAndGeographyTests();
int runMaterialPropertiesTests();
int runRadiogenicAndPhaseEquilibriumTests();
int runPlanetConservationAndEonTests();
int runSecularThermalUnitTests();
int runSecularThermalPlanetTests();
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
int runPlanetaryAstronomyAndCoriolisTests();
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
    {"voronoiAndGeography", derivean::simulation::test::runVoronoiAndGeographyTests},
    {"materialProperties", derivean::simulation::test::runMaterialPropertiesTests},
    {"radiogenicAndPhaseEquilibrium", derivean::simulation::test::runRadiogenicAndPhaseEquilibriumTests},
    {"planetConservationAndEon", derivean::simulation::test::runPlanetConservationAndEonTests},
    {"secularThermalUnits", derivean::simulation::test::runSecularThermalUnitTests},
    {"secularThermalPlanet", derivean::simulation::test::runSecularThermalPlanetTests},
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
    {"planetaryAstronomy", derivean::simulation::test::runPlanetaryAstronomyAndCoriolisTests},
    {"lunarAstronomy", derivean::simulation::test::runLunarAstronomyTests},
    {"solarCorona", derivean::simulation::test::runSolarCoronaTests},
    {"synchronousTidalSpin", derivean::simulation::test::runSynchronousTidalSpinTests},
};

} // namespace

int main(int argumentCount, char*[]) {
    if (argumentCount != 1) {
        std::puts("Usage: simulation-tests");
        return 2;
    }

    int failureCount = 0;
    const auto suiteStart = std::chrono::steady_clock::now();
    for (const SimulationTestSuite& suite : simulationTestSuites) {
        const auto start = std::chrono::steady_clock::now();
        const int suiteFailures = suite.run();
        const double elapsedSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::printf("[test-sim] timing %-26s = %5.2fs (%s)\n",
            suite.name, elapsedSeconds, suiteFailures == 0 ? "PASS" : "FAIL");
        failureCount += suiteFailures;
    }
    const double totalElapsedSeconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - suiteStart).count();

    if (failureCount > 0) {
        std::fprintf(stderr, "Simulation tests FAILED with %d failure(s) in %.2fs.\n", failureCount, totalElapsedSeconds);
        return 1;
    }
    std::printf("All simulation tests PASSED in %.2fs.\n", totalElapsedSeconds);
    return 0;
}
