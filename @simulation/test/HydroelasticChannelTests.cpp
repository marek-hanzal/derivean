#include "hydroelastic-channel/fn/AdvanceHydroelasticChannel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numeric>

namespace derivean::simulation::test {
namespace {

using namespace hydroelasticChannel;
constexpr freeSurfaceChannel::FreeSurfaceChannelGeometry geometry{3.0, 8.0, 2.0, 3000.0, 9.81};
constexpr double stepSeconds = 1.0 / 120.0;
constexpr double youngModulusPascals = 170.0e9;
constexpr double poissonRatio = 0.25;
constexpr std::array thicknesses{0.0625, 0.0625, 0.0625};

[[nodiscard]] double energy(const HydroelasticChannelBalance& balance) {
    return balance.liquid.potentialEnergyJoules + balance.liquid.kineticEnergyJoules +
        balance.bendingEnergyJoules + balance.lidKineticEnergyJoules;
}

[[nodiscard]] bool near(double actual, double expected, double tolerance) {
    return std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected));
}

} // namespace

int runHydroelasticChannelTests() {
    const auto model = prepareHydroelasticChannel(geometry, thicknesses, geometry.densityKilogramsPerCubicMeter,
        youngModulusPascals, poissonRatio, stepSeconds);
    if (!model) return 1;
    HydroelasticChannelWorkspace scratch;
    HydroelasticChannelStep trial;
    const freeSurfaceChannel::FreeSurfaceChannelState flat{{0.0, 0.0, 0.0}, {0.0, 0.0}};
    const bool rest = advanceHydroelasticChannel(*model, flat, trial, scratch) &&
        trial.surface.cellSurfaceOffsetsMeters == flat.cellSurfaceOffsetsMeters &&
        trial.surface.faceVelocitiesMetersPerSecond == flat.faceVelocitiesMetersPerSecond &&
        std::ranges::all_of(trial.lidPressureAnomaliesPascals, [](double value) { return value == 0.0; });

    constexpr double initialSpeed = 0.07;
    freeSurfaceChannel::FreeSurfaceChannelState current{{0.0, 0.0, 0.0}, {-initialSpeed, initialSpeed}};
    const double initialEnergy = energy(measureHydroelasticChannel(*model, current));
    const double initialMass = measureHydroelasticChannel(*model, current).liquid.massKilograms;

    // [1, -2, 1] has Laplacian eigenvalue 3 and curvature-energy eigenvalue 6 on this grid.
    const double rigidity = youngModulusPascals * std::pow(thicknesses.front(), 3.0) /
        (12.0 * (1.0 - poissonRatio * poissonRatio));
    const double bendingStiffness = 6.0 * rigidity / std::pow(geometry.cellLengthMeters, 4.0);
    const double lidMassPerArea = geometry.densityKilogramsPerCubicMeter * thicknesses.front();
    const double wavenumberSquared = 3.0 / (geometry.cellLengthMeters * geometry.cellLengthMeters);
    const double frequency = std::sqrt(geometry.referenceDepthMeters * wavenumberSquared *
        (geometry.gravityMetersPerSecondSquared + bendingStiffness / geometry.densityKilogramsPerCubicMeter) /
        (1.0 + lidMassPerArea * geometry.referenceDepthMeters * wavenumberSquared / geometry.densityKilogramsPerCubicMeter));
    const double midpointPhase = 2.0 * std::atan(0.5 * frequency * stepSeconds);
    const double amplitude = geometry.referenceDepthMeters * initialSpeed / (geometry.cellLengthMeters * frequency);

    bool mode = true;
    bool balance = true;
    bool pressure = true;
    for (unsigned step = 1; step <= 1200; ++step) {
        if (!advanceHydroelasticChannel(*model, current, trial, scratch)) return 1;
        const double displacement = amplitude * std::sin(step * midpointPhase);
        const double velocity = initialSpeed * std::cos(step * midpointPhase);
        mode = mode && near(trial.surface.cellSurfaceOffsetsMeters[0], displacement, 1e-12) &&
            near(trial.surface.cellSurfaceOffsetsMeters[1], -2.0 * displacement, 1e-12) &&
            near(trial.surface.cellSurfaceOffsetsMeters[2], displacement, 1e-12) &&
            near(trial.surface.faceVelocitiesMetersPerSecond[0], -velocity, 1e-12);
        const auto measured = measureHydroelasticChannel(*model, trial.surface);
        balance = balance && near(measured.liquid.massKilograms, initialMass, 1e-12) &&
            near(energy(measured), initialEnergy, 1e-11);
        const double midpointHeight = std::midpoint(current.cellSurfaceOffsetsMeters[0], trial.surface.cellSurfaceOffsetsMeters[0]);
        const double expectedLidPressure = (bendingStiffness - lidMassPerArea * frequency * frequency) * midpointHeight;
        pressure = pressure && near(trial.lidPressureAnomaliesPascals[0], expectedLidPressure, 1e-9) &&
            near(trial.lidPressureAnomaliesPascals[1], -2.0 * expectedLidPressure, 1e-9);
        const auto& drivingPressure = trial.drivingPressureAnomaliesPascals;
        const double momentumChange = (current.faceVelocitiesMetersPerSecond[0] - trial.surface.faceVelocitiesMetersPerSecond[0]) *
            geometry.densityKilogramsPerCubicMeter * geometry.cellLengthMeters / stepSeconds;
        pressure = pressure && near(momentumChange, drivingPressure[1] - drivingPressure[0], 1e-9);
        std::swap(current, trial.surface);
    }
    std::printf("[hydroelastic channel] rest=%d normal mode=%d mass and energy=%d pressure and momentum=%d\n",
        rest, mode, balance, pressure);
    return rest && mode && balance && pressure ? 0 : 1;
}

} // namespace derivean::simulation::test
