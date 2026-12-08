#include "connected-liquid-columns/fn/AdvanceConnectedLiquidColumns.hpp"
#include "connected-liquid-columns/fn/MeasureConnectedLiquidColumns.hpp"

#include "hydrostatic-head/fn/ComputeHydrostaticHeadPressure.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::connectedLiquidColumns {

namespace {

struct ConnectedColumnMotion {
    double leftHeightMeters;
    double rightHeightMeters;
    double liquidLengthOverAreaPerMeter;
    double angularFrequencyRadiansPerSecond;
};

[[nodiscard]] bool isPositiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

[[nodiscard]] std::optional<ConnectedColumnMotion> describeConnectedColumnMotion(
    ConnectedLiquidColumnGeometry geometry, ConnectedLiquidColumnState state) noexcept {
    if (!isPositiveFinite(geometry.columnAreaSquareMeters) || !isPositiveFinite(geometry.passageAreaSquareMeters) ||
        !isPositiveFinite(geometry.passageLengthMeters) || !isPositiveFinite(geometry.passageTopMeters) ||
        !isPositiveFinite(geometry.densityKilogramsPerCubicMeter) || !isPositiveFinite(geometry.gravityMetersPerSecondSquared) ||
        !isPositiveFinite(state.leftVolumeCubicMeters) || !isPositiveFinite(state.rightVolumeCubicMeters) ||
        !std::isfinite(state.leftToRightFlowCubicMetersPerSecond)) {
        return std::nullopt;
    }
    const double leftHeightMeters = state.leftVolumeCubicMeters / geometry.columnAreaSquareMeters;
    const double rightHeightMeters = state.rightVolumeCubicMeters / geometry.columnAreaSquareMeters;
    const double combinedHeightMeters = leftHeightMeters + rightHeightMeters;
    // Incompressibility sets a single volume flow. Each moving section contributes its length divided by its area.
    const double liquidLengthOverAreaPerMeter = geometry.passageLengthMeters / geometry.passageAreaSquareMeters +
        combinedHeightMeters / geometry.columnAreaSquareMeters;
    const double angularFrequencyRadiansPerSecond = std::sqrt(
        (geometry.gravityMetersPerSecondSquared / liquidLengthOverAreaPerMeter) * (2.0 / geometry.columnAreaSquareMeters));
    const double headAmplitudeMeters = std::hypot(leftHeightMeters - rightHeightMeters,
        (state.leftToRightFlowCubicMetersPerSecond / angularFrequencyRadiansPerSecond) * (2.0 / geometry.columnAreaSquareMeters));
    const double lowestSurfaceMeters = 0.5 * (combinedHeightMeters - headAmplitudeMeters);
    if (!isPositiveFinite(liquidLengthOverAreaPerMeter) || !isPositiveFinite(angularFrequencyRadiansPerSecond) ||
        !std::isfinite(lowestSurfaceMeters) || lowestSurfaceMeters <= geometry.passageTopMeters) {
        return std::nullopt;
    }
    return ConnectedColumnMotion{
        leftHeightMeters, rightHeightMeters, liquidLengthOverAreaPerMeter, angularFrequencyRadiansPerSecond,
    };
}

} // namespace

std::optional<ConnectedLiquidColumnState> advanceConnectedLiquidColumns(
    ConnectedLiquidColumnGeometry geometry, ConnectedLiquidColumnState state, double stepSeconds) noexcept {
    if (!std::isfinite(stepSeconds) || stepSeconds < 0.0) {
        return std::nullopt;
    }
    const auto motion = describeConnectedColumnMotion(geometry, state);
    if (!motion) {
        return std::nullopt;
    }
    if (stepSeconds == 0.0) {
        return state;
    }
    const double frequency = motion->angularFrequencyRadiansPerSecond;
    const double phaseRadians = frequency * stepSeconds;
    if (!std::isfinite(phaseRadians)) {
        return std::nullopt;
    }

    // Mungan and Sheldon-Coulson (2021), §2: each outgoing volume is the other column's incoming volume.
    // Equal areas keep the combined liquid length constant. The excess volume and flow then form an oscillator.
    const double excessVolume = 0.5 * (state.leftVolumeCubicMeters - state.rightVolumeCubicMeters);
    const double sine = std::sin(phaseRadians);
    const double halfSine = std::sin(0.5 * phaseRadians);
    const double transferredVolume = excessVolume * (2.0 * halfSine * halfSine) +
        state.leftToRightFlowCubicMetersPerSecond * (sine / frequency);
    const ConnectedLiquidColumnState next{
        state.leftVolumeCubicMeters - transferredVolume,
        state.rightVolumeCubicMeters + transferredVolume,
        state.leftToRightFlowCubicMetersPerSecond * std::cos(phaseRadians) + excessVolume * frequency * sine,
    };
    if (!isPositiveFinite(next.leftVolumeCubicMeters) || !isPositiveFinite(next.rightVolumeCubicMeters) ||
        !std::isfinite(next.leftToRightFlowCubicMetersPerSecond)) {
        return std::nullopt;
    }
    return next;
}

std::optional<ConnectedLiquidColumnReadings> measureConnectedLiquidColumns(
    ConnectedLiquidColumnGeometry geometry, ConnectedLiquidColumnState state) noexcept {
    const auto motion = describeConnectedColumnMotion(geometry, state);
    if (!motion) {
        return std::nullopt;
    }
    const auto pressure = hydrostaticHead::computeHydrostaticHeadPressurePascals(geometry.densityKilogramsPerCubicMeter,
        geometry.gravityMetersPerSecondSquared, motion->leftHeightMeters - motion->rightHeightMeters);
    const double passageVolume = geometry.passageAreaSquareMeters * geometry.passageLengthMeters;
    const double totalMass = geometry.densityKilogramsPerCubicMeter *
        (state.leftVolumeCubicMeters + state.rightVolumeCubicMeters + passageVolume);
    const double gravitationalEnergy = 0.5 * geometry.densityKilogramsPerCubicMeter * geometry.gravityMetersPerSecondSquared *
        (state.leftVolumeCubicMeters * motion->leftHeightMeters + state.rightVolumeCubicMeters * motion->rightHeightMeters +
            passageVolume * geometry.passageTopMeters);
    const double flow = state.leftToRightFlowCubicMetersPerSecond;
    const double kineticEnergy =
        (0.5 * geometry.densityKilogramsPerCubicMeter * motion->liquidLengthOverAreaPerMeter * flow) * flow;
    const double periodSeconds = 2.0 * std::numbers::pi / motion->angularFrequencyRadiansPerSecond;
    if (!pressure || !isPositiveFinite(totalMass) || !std::isfinite(gravitationalEnergy) ||
        !std::isfinite(kineticEnergy) || !isPositiveFinite(periodSeconds)) {
        return std::nullopt;
    }
    return ConnectedLiquidColumnReadings{
        motion->leftHeightMeters, motion->rightHeightMeters, *pressure, totalMass, gravitationalEnergy, kineticEnergy, periodSeconds,
    };
}

} // namespace derivean::simulation::connectedLiquidColumns
