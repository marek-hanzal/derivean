#include "post-impact-covered-melt/fn/ControlPostImpactCoveredMeltFlow.hpp"

#include "damped-oscillator/fn/AdvanceDampedOscillator.hpp"
#include "post-impact-covered-melt/constant/PostImpactCoveredMeltLimits.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::postImpact {
namespace {

[[nodiscard]] std::optional<double> exchangeLiquid(PostImpactCoveredMeltReading& state, double massTowardSecondKilograms) noexcept {
    const std::size_t donor = massTowardSecondKilograms >= 0.0 ? 0U : 1U;
    if (!std::isfinite(massTowardSecondKilograms) || std::abs(massTowardSecondKilograms) >= state.massesKilograms[donor]) {
        return std::nullopt;
    }
    const double enthalpyTowardSecondJoules = massTowardSecondKilograms *
        (state.enthalpiesJoules[donor] / state.massesKilograms[donor]);
    state.massesKilograms[0] -= massTowardSecondKilograms;
    state.massesKilograms[1] += massTowardSecondKilograms;
    state.enthalpiesJoules[0] -= enthalpyTowardSecondJoules;
    state.enthalpiesJoules[1] += enthalpyTowardSecondJoules;
    if (!std::isfinite(state.massesKilograms[0] + state.massesKilograms[1]) ||
        !std::isfinite(state.enthalpiesJoules[0] + state.enthalpiesJoules[1])) return std::nullopt;
    return enthalpyTowardSecondJoules;
}

} // namespace

std::optional<PostImpactCoveredMeltFlow> startPostImpactCoveredMeltFlow(
    const PostImpactCoveredMeltLayer& layer, double preparedFirstCellMassFraction) noexcept {
    if (!std::isfinite(preparedFirstCellMassFraction) || std::abs(preparedFirstCellMassFraction) > coveredMeltControlMassFraction ||
        !(layer.crossSectionSquareMeters > 0) || !(layer.centerDistanceMeters > 0) ||
        !(layer.referenceDensityKilogramsPerCubicMeter > 0) ||
        !(layer.referencePressurePascals >= 0 && layer.referencePressurePascals <= dryPeridotiteMeltMeasuredPressureLimitPascals) ||
        !(layer.massesKilograms[0] > 0 && layer.massesKilograms[1] > 0) ||
        !(layer.enthalpiesJoules[0] > 0 && layer.enthalpiesJoules[1] > 0)) return std::nullopt;

    const double bulkModulus = dryPeridotiteMeltBulkModulusAtZeroPressurePascals +
        dryPeridotiteMeltBulkModulusPressureDerivative * layer.referencePressurePascals;
    // At fixed volumes, each side's pressure responds to its own fractional change in mass.
    const double pressureChangePerKilogram = bulkModulus * (1.0 / layer.massesKilograms[0] + 1.0 / layer.massesKilograms[1]);
    const double angularFrequency = std::sqrt(pressureChangePerKilogram * layer.crossSectionSquareMeters / layer.centerDistanceMeters);
    const double duration = (0.5 * std::numbers::pi) / angularFrequency;
    const double smallerMass = std::min(layer.massesKilograms[0], layer.massesKilograms[1]);
    const double preparedMass = preparedFirstCellMassFraction * smallerMass;
    const double equilibriumOffset = layer.referencePressureDifferencePascals / pressureChangePerKilogram;
    const double initialOffset = equilibriumOffset + preparedMass;
    if (!std::isfinite(duration) || duration <= 0.0 || !std::isfinite(initialOffset) ||
        std::abs(equilibriumOffset) > coveredMeltControlMassFraction * smallerMass) return std::nullopt;

    PostImpactCoveredMeltReading initial{.elapsedSeconds = 0.0, .massesKilograms = layer.massesKilograms,
        .enthalpiesJoules = layer.enthalpiesJoules, .pressureDifferencePascals = pressureChangePerKilogram * initialOffset};
    if (!exchangeLiquid(initial, -preparedMass)) return std::nullopt;
    initial.compressionEnergyJoules = 0.5 * initial.pressureDifferencePascals * initialOffset /
        layer.referenceDensityKilogramsPerCubicMeter;
    if (!std::isfinite(initial.compressionEnergyJoules)) return std::nullopt;
    return PostImpactCoveredMeltFlow{layer, initial, initial, initialOffset, pressureChangePerKilogram, angularFrequency,
        duration, preparedFirstCellMassFraction};
}

bool advancePostImpactCoveredMeltFlow(PostImpactCoveredMeltFlow& flow, double seconds) noexcept {
    if (!std::isfinite(seconds) || seconds <= 0.0) return false;
    const double elapsed = std::min(flow.durationSeconds, flow.accepted.elapsedSeconds + seconds);
    if (!(elapsed > flow.accepted.elapsedSeconds)) return false;
    const auto motion = dampedOscillator::advanceDampedOscillator({flow.initialOffsetFromPressureBalanceKilograms, 0.0},
        flow.angularFrequencyRadiansPerSecond, 0.0, elapsed);
    if (!motion) return false;
    const double halfSine = std::sin(0.5 * flow.angularFrequencyRadiansPerSecond * elapsed);
    const bool pressureBalanced = elapsed == flow.durationSeconds;
    const double remainingOffset = pressureBalanced ? 0.0 : motion->displacement;

    // Sample the same release on every step. Before pressure balance there is just one donor.
    auto reading = flow.initial;
    reading.elapsedSeconds = elapsed;
    reading.transferredMassKilograms = pressureBalanced ? flow.initialOffsetFromPressureBalanceKilograms :
        (2.0 * halfSine * halfSine) * flow.initialOffsetFromPressureBalanceKilograms;
    const auto transferredEnthalpy = exchangeLiquid(reading, reading.transferredMassKilograms);
    if (!transferredEnthalpy) return false;
    reading.transferredEnthalpyJoules = *transferredEnthalpy;

    const auto& layer = flow.layer;
    const double massPerFaceTravel = layer.referenceDensityKilogramsPerCubicMeter * layer.crossSectionSquareMeters;
    reading.pressureDifferencePascals = flow.pressureChangePerTransferredKilogram * remainingOffset;
    reading.faceVelocityMetersPerSecond = -motion->displacementRatePerSecond / massPerFaceTravel;
    reading.kineticEnergyJoules = 0.5 * massPerFaceTravel * layer.centerDistanceMeters *
        reading.faceVelocityMetersPerSecond * reading.faceVelocityMetersPerSecond;
    reading.compressionEnergyJoules = 0.5 * reading.pressureDifferencePascals * remainingOffset /
        layer.referenceDensityKilogramsPerCubicMeter;
    if (!std::isfinite(reading.kineticEnergyJoules + reading.compressionEnergyJoules)) return false;
    flow.accepted = reading;
    return true;
}

} // namespace derivean::simulation::postImpact
