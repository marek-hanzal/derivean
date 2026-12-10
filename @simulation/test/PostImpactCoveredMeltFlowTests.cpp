#include "post-impact-covered-melt/fn/ControlPostImpactCoveredMeltFlow.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

bool agrees(double actual, double expected, double scale = 1.0) {
    return std::abs(actual - expected) <= 1e-12 * std::max(std::abs(expected), scale);
}

bool verifyRelease() {
    using namespace postImpact;
    const PostImpactCoveredMeltLayer layer{.edgeIndex = 5,
                                           .regions = {2, 4},
                                           .shallowDepthMeters = 200,
                                           .deepDepthMeters = 210,
                                           .crossSectionSquareMeters = 20,
                                           .centerDistanceMeters = 100,
                                           .referenceDensityKilogramsPerCubicMeter = 4000,
                                           .referencePressurePascals = 1e9,
                                           .massesKilograms = {1e7, 2e7},
                                           .enthalpiesJoules = {2e13, 6e13},
                                           .surfaceAreasSquareMeters = {250, 500},
                                           .gravityMetersPerSecondSquared = 10.0};
    auto equal = startPostImpactCoveredMeltFlow(layer, 0.0);
    auto loaded = startPostImpactCoveredMeltFlow(layer, 1e-5);
    auto reverse = startPostImpactCoveredMeltFlow(layer, -1e-5);
    if (!equal || !loaded || !reverse) {
        return false;
    }
    const double duration = loaded->durationSeconds;
    const auto initial = loaded->accepted;
    const auto reversedInitial = reverse->accepted;
    if (!(initial.pressureDifferencePascals > 0) || initial.faceVelocityMetersPerSecond != 0 ||
        !agrees(initial.massesKilograms[0] - layer.massesKilograms[0], 100) ||
        !agrees(initial.enthalpiesJoules[0] - layer.enthalpiesJoules[0], 300'000'000) ||
        !advancePostImpactCoveredMeltFlow(*equal, duration) || equal->accepted.transferredMassKilograms != 0 ||
        equal->accepted.pressureDifferencePascals != 0 || equal->accepted.enthalpiesJoules != layer.enthalpiesJoules) {
        return false;
    }

    const double restoringPressurePerMeter =
        layer.referenceDensityKilogramsPerCubicMeter * layer.gravityMetersPerSecondSquared;
    const auto supportsAddedMass = [&](std::size_t side, double addedMass) {
        const double pressure = initial.pressureAnomaliesPascals[side];
        const double displacement = initial.coverDisplacementsMeters[side];
        const double addedVolume = layer.surfaceAreasSquareMeters[side] * displacement;
        constexpr double bulkModulusPascals = 31.3e9;
        const double compressedVolume =
            layer.massesKilograms[side] / layer.referenceDensityKilogramsPerCubicMeter * pressure / bulkModulusPascals;
        return agrees(pressure, restoringPressurePerMeter * displacement) &&
               agrees(addedVolume + compressedVolume, addedMass / layer.referenceDensityKilogramsPerCubicMeter);
    };
    if (!supportsAddedMass(0, 100.0) || !supportsAddedMass(1, -100.0)) {
        return false;
    }

    auto replay = *loaded;
    if (!advancePostImpactCoveredMeltFlow(*loaded, duration) || !advancePostImpactCoveredMeltFlow(*reverse, duration) ||
        !advancePostImpactCoveredMeltFlow(replay, duration / 2) ||
        !advancePostImpactCoveredMeltFlow(replay, duration / 2) || advancePostImpactCoveredMeltFlow(*loaded, 1.0)) {
        return false;
    }
    const auto& accepted = loaded->accepted;
    const auto& opposite = reverse->accepted;
    if (!agrees(accepted.transferredMassKilograms, 100) || !agrees(opposite.transferredMassKilograms, -100) ||
        accepted.pressureDifferencePascals != 0 || accepted.faceVelocityMetersPerSecond <= 0 ||
        accepted.faceVelocityMetersPerSecond != -opposite.faceVelocityMetersPerSecond || accepted != replay.accepted) {
        return false;
    }
    const double donorEnthalpy = initial.enthalpiesJoules[0] / initial.massesKilograms[0];
    const double reverseDonorEnthalpy = reversedInitial.enthalpiesJoules[1] / reversedInitial.massesKilograms[1];
    return agrees(accepted.transferredEnthalpyJoules, 100 * donorEnthalpy) &&
           agrees(opposite.transferredEnthalpyJoules, -100 * reverseDonorEnthalpy) &&
           agrees(accepted.massesKilograms[0] + accepted.massesKilograms[1], 3e7) &&
           agrees(accepted.enthalpiesJoules[0] + accepted.enthalpiesJoules[1], 8e13) &&
           agrees(accepted.kineticEnergyJoules + accepted.compressionEnergyJoules +
                      accepted.coverGravitationalEnergyJoules,
                  initial.compressionEnergyJoules + initial.coverGravitationalEnergyJoules) &&
           !startPostImpactCoveredMeltFlow(layer, 1.0);
}

} // namespace

int runPostImpactCoveredMeltFlowTests() {
    const bool release = verifyRelease();
    std::printf(
        "[covered planetary melt] rest, reversible direction, donor enthalpy, paired mass and energy, replay=%d\n",
        release);
    return release ? 0 : 1;
}

} // namespace derivean::simulation::test
