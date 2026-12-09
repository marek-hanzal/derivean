#include "cooling-channel/fn/AdvanceCoolingChannel.hpp"
#include "cooling-channel/fn/InitializeCoolingChannel.hpp"
#include "cooling-channel/fn/ReadCoolingChannelCell.hpp"
#include "free-surface-channel/fn/MeasureFreeSurfaceChannel.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>

namespace derivean::simulation::test {
namespace {

using namespace coolingChannel;
constexpr freeSurfaceChannel::FreeSurfaceChannelGeometry geometry{3.0, 8.0, 2.0, 3000.0, 9.81};
constexpr auto& reference = thermalSphere::referenceThermalSphere;
constexpr CoolingChannelMaterial material{reference.phaseChange, reference.specificHeatCapacityJoulesPerKilogramKelvin,
    reference.emissivity};
constexpr double stepSeconds = 1.0 / 120.0;

[[nodiscard]] double totalEnergy(const CoolingChannelState& state) {
    const auto mechanical = measureFreeSurfaceChannel(geometry, state.channel);
    return std::accumulate(state.cellEnthalpiesJoules.begin(), state.cellEnthalpiesJoules.end(), state.radiatedJoules) +
        mechanical.kineticEnergyJoules + mechanical.potentialEnergyJoules;
}

[[nodiscard]] bool flatTemperatureMatchesAnalyticCooling() {
    auto state = initializeLiquidCoolingChannel(geometry, material, {{0.0, 0.0}, {0.0}});
    constexpr double durationSeconds = 300.0;
    constexpr int steps = static_cast<int>(durationSeconds / stepSeconds);
    for (int step = 0; step < steps; ++step) {
        auto after = advanceCoolingChannel(geometry, material, state, stepSeconds);
        if (!after || after->channel.cellSurfaceOffsetsMeters != state.channel.cellSurfaceOffsetsMeters ||
            after->channel.faceVelocitiesMetersPerSecond != state.channel.faceVelocitiesMetersPerSecond) return false;
        state = std::move(*after);
    }
    const double effectiveArealHeatCapacity = geometry.densityKilogramsPerCubicMeter * geometry.referenceDepthMeters *
        (material.specificHeatCapacityJoulesPerKilogramKelvin + material.phase.fusionEnthalpyJoulesPerKilogram /
            (material.phase.liquidusKelvin - material.phase.solidusKelvin));
    const double inverseTemperatureCubed = std::pow(material.phase.liquidusKelvin, -3.0) +
        3.0 * material.emissivity * simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
            durationSeconds / effectiveArealHeatCapacity;
    const double actualTemperature = readCoolingChannelCellTemperatureKelvin(geometry, material, state, 0);
    // Radiative flux is evaluated at the beginning of each thermal substep.
    return std::abs(actualTemperature - 1.0 / std::cbrt(inverseTemperatureCubed)) < 0.001;
}

[[nodiscard]] bool locksDeformedWetSample() {
    // Start close to the solidus to see motion and full solidification within this test.
    constexpr double meltFraction = 0.0015;
    const double weight = std::sqrt(meltFraction);
    auto state = initializeLiquidCoolingChannel(geometry, material, {{-0.1, 0.2, -0.1}, {-0.03 * weight, 0.03 * weight}});
    for (double& enthalpy : state.cellEnthalpiesJoules) enthalpy *= meltFraction;
    std::ranges::fill(state.faceDepthWeights, weight);
    const auto initialOffsets = state.channel.cellSurfaceOffsetsMeters;
    const double initialEnergy = totalEnergy(state);
    const double initialMass = measureFreeSurfaceChannel(geometry, state.channel).massKilograms;
    int steps = 0;
    double worstEnergyDrift = 0.0;
    double worstMassDrift = 0.0;
    while (std::ranges::any_of(state.cellEnthalpiesJoules, [](double energy) { return energy > 0.0; }) &&
        steps < 120 * 180) {
        auto next = advanceCoolingChannel(geometry, material, state, stepSeconds);
        if (!next || next->radiatedJoules <= state.radiatedJoules) return false;
        state = std::move(*next);
        ++steps;
        worstEnergyDrift = std::max(worstEnergyDrift, std::abs(totalEnergy(state) / initialEnergy - 1.0));
        worstMassDrift = std::max(worstMassDrift,
            std::abs(measureFreeSurfaceChannel(geometry, state.channel).massKilograms / initialMass - 1.0));
    }
    const auto bounds = std::ranges::minmax(state.channel.cellSurfaceOffsetsMeters);
    const auto cooledFurther = advanceCoolingChannel(geometry, material, state, stepSeconds);
    std::printf("[cooling-channel] froze at %.2f s, relief %.5f m, mass drift %.3g, energy drift %.3g\n",
        steps * stepSeconds, bounds.max - bounds.min, worstMassDrift, worstEnergyDrift);
    return cooledFurther && state.radiatedJoules > 0.0 && steps < 120 * 180 &&
        state.channel.cellSurfaceOffsetsMeters != initialOffsets && bounds.max > bounds.min &&
        cooledFurther->channel.cellSurfaceOffsetsMeters == state.channel.cellSurfaceOffsetsMeters &&
        std::ranges::all_of(state.channel.faceVelocitiesMetersPerSecond, [](double value) { return value == 0.0; }) &&
        worstMassDrift < 1.0e-12 && worstEnergyDrift < 1.0e-11;
}

} // namespace

int runCoolingChannelTests() {
    const bool flat = flatTemperatureMatchesAnalyticCooling();
    const bool solid = locksDeformedWetSample();
    auto invalidState = initializeLiquidCoolingChannel(geometry, material, {{0.0}, {}});
    invalidState.cellEnthalpiesJoules.front() = std::numeric_limits<double>::quiet_NaN();
    const bool rejectsInvalidState = !advanceCoolingChannel(geometry, material, invalidState, 0.0) &&
        !advanceCoolingChannel(geometry, material, invalidState, stepSeconds);
    std::printf("[cooling-channel] flat analytic cooling=%d, locks transferred relief=%d, rejects invalid state=%d\n",
        flat, solid, rejectsInvalidState);
    return !(flat && solid && rejectsInvalidState);
}

} // namespace derivean::simulation::test
