#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runPlanetContinuousSampleTests() {
    const planet::PlanetConfiguration configuration{};
    const auto grid = sphere::buildVoronoiSphereGrid(3000.0, configuration.planetRadiusMeters, 0U);
    const auto [wetCellIndex, firstDryCellIndex, secondDryCellIndex] = grid.triangles.front().vertexIndices;

    constexpr double wetDepthMeters = 1.0e-4;
    constexpr double wetTemperatureKelvin = 290.0;
    constexpr auto water = material::MaterialIdentifier::Water;
    const double wetSpecificEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(wetTemperatureKelvin, water);
    planet::PlanetState state{};
    state.primaryFluidMaterial = water;
    state.fluidDepthMeters.resize(grid.totalCellCount);
    state.bedrockElevationMeters.resize(grid.totalCellCount);
    state.depthTemperatureProduct.resize(grid.totalCellCount);
    state.momentumComponentX.resize(grid.totalCellCount);
    state.momentumComponentY.resize(grid.totalCellCount);
    state.momentumComponentZ.resize(grid.totalCellCount);
    state.fluidDepthMeters[wetCellIndex] = wetDepthMeters;
    state.depthTemperatureProduct[wetCellIndex] = wetDepthMeters * wetSpecificEnthalpy;

    const auto wetDirection = grid.cellDirections[wetCellIndex];
    const auto dryEdgeMidpoint = math::scaleVector(
        math::addVectors(grid.cellDirections[firstDryCellIndex], grid.cellDirections[secondDryCellIndex]), 0.5
    );
    const auto queryDirection = [&](double wetWeight) {
        // The ray through this chord triangle point has the chosen barycentric weights.
        return math::normalizeVector(math::addVectors(
            math::scaleVector(wetDirection, wetWeight), math::scaleVector(dryEdgeMidpoint, 1.0 - wetWeight)
        ));
    };

    int failures = 0;
    for (const double wetWeight : std::array{0.005, 0.01, 0.05}) {
        const auto sample = planet::samplePlanetContinuousAtDirection(grid, configuration, state, queryDirection(wetWeight));
        const bool passed = std::abs(sample.fluidDepthMeters - wetWeight * wetDepthMeters) < 1.0e-14 &&
            std::abs(sample.specificEnthalpyEquivalentKelvin - wetSpecificEnthalpy) < 1.0e-9 &&
            std::abs(sample.temperatureKelvin - wetTemperatureKelvin) < 1.0e-9 &&
            sample.solidFraction == 0.0 && sample.materialIdentifier == water;
        std::printf(
            "[%s] #320 water film at %.3f um: %.6f K, specific enthalpy %.6f K-eq, solid fraction %.3f\n",
            passed ? "PASS" : "FAIL", sample.fluidDepthMeters * 1.0e6, sample.temperatureKelvin,
            sample.specificEnthalpyEquivalentKelvin, sample.solidFraction
        );
        failures += static_cast<int>(!passed);
    }

    // A residual payload in a drained column cannot contribute to a wholly dry sample.
    state.fluidDepthMeters[wetCellIndex] = 0.0;
    const auto drySample = planet::samplePlanetContinuousAtDirection(grid, configuration, state, queryDirection(0.005));
    const bool dryPassed = drySample.fluidDepthMeters == 0.0 && drySample.specificEnthalpyEquivalentKelvin == 0.0 &&
        drySample.solidFraction == 1.0;
    std::printf(
        "[%s] #320 dry sample specific enthalpy %.6f K-eq, solid fraction %.3f\n",
        dryPassed ? "PASS" : "FAIL", drySample.specificEnthalpyEquivalentKelvin, drySample.solidFraction
    );

    state.depthRateMetersPerSecond.resize(grid.totalCellCount);
    state.temperatureRateKelvinPerSecond.resize(grid.totalCellCount);
    state.depthRateMetersPerSecond[wetCellIndex] = 0.5;
    state.depthRateMetersPerSecond[firstDryCellIndex] = -0.125;
    state.depthRateMetersPerSecond[secondDryCellIndex] = 0.375;
    state.temperatureRateKelvinPerSecond[wetCellIndex] = -2.0;
    state.temperatureRateKelvinPerSecond[firstDryCellIndex] = 0.5;
    state.temperatureRateKelvinPerSecond[secondDryCellIndex] = 0.5;
    const auto rateSample = planet::samplePlanetContinuousAtDirection(grid, configuration, state, queryDirection(0.25));
    const bool ratesPassed = rateSample.depthRateMetersPerSecond && rateSample.temperatureRateKelvinPerSecond &&
        std::abs(*rateSample.depthRateMetersPerSecond - 0.21875) < 1.0e-9 &&
        std::abs(*rateSample.temperatureRateKelvinPerSecond + 0.125) < 1.0e-9;
    std::printf("[%s] #348 signed rates at barycentric weights 1/4, 3/8, 3/8\n", ratesPassed ? "PASS" : "FAIL");
    return failures + static_cast<int>(!dryPassed) + static_cast<int>(!ratesPassed);
}

} // namespace derivean::simulation::test
