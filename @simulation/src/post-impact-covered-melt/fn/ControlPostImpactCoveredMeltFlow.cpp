#include "post-impact-covered-melt/fn/ControlPostImpactCoveredMeltFlow.hpp"

#include "damped-oscillator/fn/AdvanceDampedOscillator.hpp"
#include "post-impact-covered-melt/constant/PostImpactCoveredMeltLimits.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::postImpact {
namespace {

[[nodiscard]] std::optional<double> exchangeLiquid(PostImpactCoveredMeltReading& state,
                                                   double massTowardSecondKilograms) noexcept {
    const std::size_t donor = massTowardSecondKilograms >= 0.0 ? 0U : 1U;
    if (!std::isfinite(massTowardSecondKilograms) ||
        std::abs(massTowardSecondKilograms) >= state.massesKilograms[donor]) {
        return std::nullopt;
    }
    const double enthalpyTowardSecondJoules =
        massTowardSecondKilograms * (state.enthalpiesJoules[donor] / state.massesKilograms[donor]);
    state.massesKilograms[0] -= massTowardSecondKilograms;
    state.massesKilograms[1] += massTowardSecondKilograms;
    state.enthalpiesJoules[0] -= enthalpyTowardSecondJoules;
    state.enthalpiesJoules[1] += enthalpyTowardSecondJoules;
    if (!std::isfinite(state.massesKilograms[0] + state.massesKilograms[1]) ||
        !std::isfinite(state.enthalpiesJoules[0] + state.enthalpiesJoules[1])) {
        return std::nullopt;
    }
    return enthalpyTowardSecondJoules;
}

void measurePressureAndCover(PostImpactCoveredMeltReading& reading, const PostImpactCoveredMeltFlow& flow,
                             double remainingOffsetKilograms) noexcept {
    const auto& layer = flow.layer;
    const double restoringPressurePerMeter =
        layer.referenceDensityKilogramsPerCubicMeter * layer.gravityMetersPerSecondSquared;
    reading.compressionEnergyJoules = 0.0;
    reading.coverGravitationalEnergyJoules = 0.0;
    for (std::size_t side = 0; side < layer.regions.size(); ++side) {
        const double signedMass = side == 0 ? remainingOffsetKilograms : -remainingOffsetKilograms;
        const double pressure = signedMass * flow.pressureSensitivityPascalsPerKilogram[side];
        const double displacement = pressure / restoringPressurePerMeter;
        const double referenceVolume = layer.massesKilograms[side] / layer.referenceDensityKilogramsPerCubicMeter;
        reading.pressureAnomaliesPascals[side] = pressure;
        reading.coverDisplacementsMeters[side] = displacement;
        reading.compressionEnergyJoules += 0.5 * pressure * (pressure / flow.bulkModulusPascals) * referenceVolume;
        reading.coverGravitationalEnergyJoules += 0.5 * pressure * displacement * layer.surfaceAreasSquareMeters[side];
    }
    reading.pressureDifferencePascals = reading.pressureAnomaliesPascals[0] - reading.pressureAnomaliesPascals[1];
}

} // namespace

std::optional<PostImpactCoveredMeltFlow> startPostImpactCoveredMeltFlow(const PostImpactCoveredMeltLayer& layer,
                                                                        double preparedFirstCellMassFraction) noexcept {
    if (!std::isfinite(preparedFirstCellMassFraction) ||
        std::abs(preparedFirstCellMassFraction) > coveredMeltControlMassFraction ||
        !(layer.crossSectionSquareMeters > 0) || !(layer.centerDistanceMeters > 0) ||
        !(layer.referenceDensityKilogramsPerCubicMeter > 0) || !(layer.gravityMetersPerSecondSquared > 0) ||
        !(layer.surfaceAreasSquareMeters[0] > 0 && layer.surfaceAreasSquareMeters[1] > 0) ||
        !(layer.referencePressurePascals >= 0 &&
          layer.referencePressurePascals <= dryPeridotiteMeltMeasuredPressureLimitPascals) ||
        !(layer.massesKilograms[0] > 0 && layer.massesKilograms[1] > 0) ||
        !(layer.enthalpiesJoules[0] > 0 && layer.enthalpiesJoules[1] > 0)) {
        return std::nullopt;
    }

    const double bulkModulus = dryPeridotiteMeltBulkModulusAtZeroPressurePascals +
                               dryPeridotiteMeltBulkModulusPressureDerivative * layer.referencePressurePascals;
    // Added mass compresses the melt and lifts its cover. Both volume responses share the same pressure anomaly.
    std::array<double, 2> pressureSensitivity{};
    for (std::size_t side = 0; side < layer.regions.size(); ++side) {
        pressureSensitivity[side] =
            bulkModulus / (layer.massesKilograms[side] +
                           bulkModulus * layer.surfaceAreasSquareMeters[side] / layer.gravityMetersPerSecondSquared);
    }
    const double pressureChangePerKilogram = pressureSensitivity[0] + pressureSensitivity[1];
    const double angularFrequency =
        std::sqrt(pressureChangePerKilogram * layer.crossSectionSquareMeters / layer.centerDistanceMeters);
    const double duration = (0.5 * std::numbers::pi) / angularFrequency;
    const double smallerMass = std::min(layer.massesKilograms[0], layer.massesKilograms[1]);
    const double preparedMass = preparedFirstCellMassFraction * smallerMass;
    const double equilibriumOffset = layer.referencePressureDifferencePascals / pressureChangePerKilogram;
    const double initialOffset = equilibriumOffset + preparedMass;
    if (!std::isfinite(duration) || duration <= 0.0 || !std::isfinite(initialOffset) ||
        std::abs(equilibriumOffset) > coveredMeltControlMassFraction * smallerMass) {
        return std::nullopt;
    }

    auto flow = PostImpactCoveredMeltFlow{layer,
                                          {},
                                          {},
                                          initialOffset,
                                          pressureSensitivity,
                                          bulkModulus,
                                          angularFrequency,
                                          duration,
                                          preparedFirstCellMassFraction};
    auto& initial = flow.initial;
    initial.massesKilograms = layer.massesKilograms;
    initial.enthalpiesJoules = layer.enthalpiesJoules;
    if (!exchangeLiquid(initial, -preparedMass)) {
        return std::nullopt;
    }
    measurePressureAndCover(initial, flow, initialOffset);
    if (!std::isfinite(initial.compressionEnergyJoules + initial.coverGravitationalEnergyJoules)) {
        return std::nullopt;
    }
    flow.accepted = initial;
    return flow;
}

bool advancePostImpactCoveredMeltFlow(PostImpactCoveredMeltFlow& flow, double seconds) noexcept {
    if (!std::isfinite(seconds) || seconds <= 0.0) {
        return false;
    }
    const double elapsed = std::min(flow.durationSeconds, flow.accepted.elapsedSeconds + seconds);
    if (!(elapsed > flow.accepted.elapsedSeconds)) {
        return false;
    }
    const auto motion = dampedOscillator::advanceDampedOscillator({flow.initialOffsetFromPressureBalanceKilograms, 0.0},
                                                                  flow.angularFrequencyRadiansPerSecond, 0.0, elapsed);
    if (!motion) {
        return false;
    }
    const double halfSine = std::sin(0.5 * flow.angularFrequencyRadiansPerSecond * elapsed);
    const bool pressureBalanced = elapsed == flow.durationSeconds;
    const double remainingOffset = pressureBalanced ? 0.0 : motion->displacement;

    // Sample the same release on every step. Before pressure balance there is just one donor.
    auto reading = flow.initial;
    reading.elapsedSeconds = elapsed;
    reading.transferredMassKilograms =
        pressureBalanced ? flow.initialOffsetFromPressureBalanceKilograms
                         : (2.0 * halfSine * halfSine) * flow.initialOffsetFromPressureBalanceKilograms;
    const auto transferredEnthalpy = exchangeLiquid(reading, reading.transferredMassKilograms);
    if (!transferredEnthalpy) {
        return false;
    }
    reading.transferredEnthalpyJoules = *transferredEnthalpy;

    const auto& layer = flow.layer;
    const double massPerFaceTravel = layer.referenceDensityKilogramsPerCubicMeter * layer.crossSectionSquareMeters;
    measurePressureAndCover(reading, flow, remainingOffset);
    reading.faceVelocityMetersPerSecond = -motion->displacementRatePerSecond / massPerFaceTravel;
    reading.kineticEnergyJoules = 0.5 * massPerFaceTravel * layer.centerDistanceMeters *
                                  reading.faceVelocityMetersPerSecond * reading.faceVelocityMetersPerSecond;
    if (!std::isfinite(reading.kineticEnergyJoules + reading.compressionEnergyJoules +
                       reading.coverGravitationalEnergyJoules)) {
        return false;
    }
    flow.accepted = reading;
    return true;
}

} // namespace derivean::simulation::postImpact
