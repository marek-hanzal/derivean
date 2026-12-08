#include "connected-liquid-columns/fn/AdvanceConnectedLiquidColumns.hpp"
#include "connected-liquid-columns/fn/MeasureConnectedLiquidColumns.hpp"

#include "damped-oscillator/fn/AdvanceDampedOscillator.hpp"
#include "hydrostatic-head/fn/ComputeHydrostaticHeadPressure.hpp"
#include "plane-poiseuille-flow/fn/EvaluatePlanePoiseuilleFlow.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::connectedLiquidColumns {

namespace {

struct ConnectedColumnMotion {
    double leftHeightMeters;
    double rightHeightMeters;
    double liquidLengthOverAreaPerMeter;
    double angularFrequencyRadiansPerSecond;
    double passageResistancePascalSecondsPerCubicMeter;
};

[[nodiscard]] bool isPositiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

[[nodiscard]] std::optional<double> computePassageResistance(ConnectedLiquidColumnGeometry geometry) noexcept {
    if (geometry.passageDynamicViscosityPascalSeconds == 0.0) {
        return 0.0;
    }
    // The existing steady plane Poiseuille law gives the conductance from flow at unit head pressure.
    constexpr double unitPressurePascals = 1.0;
    const auto response = planePoiseuilleFlow::evaluatePlanePoiseuilleFlow({
        geometry.passageTopMeters, geometry.passageLengthMeters, geometry.passageAreaSquareMeters / geometry.passageTopMeters,
        geometry.passageDynamicViscosityPascalSeconds, unitPressurePascals,
    });
    if (!response || !isPositiveFinite(response->volumeFlowCubicMetersPerSecond)) {
        return std::nullopt;
    }
    const double resistance = unitPressurePascals / response->volumeFlowCubicMetersPerSecond;
    if (!isPositiveFinite(resistance)) {
        return std::nullopt;
    }
    return resistance;
}

[[nodiscard]] std::optional<ConnectedColumnMotion> describeConnectedColumnMotion(
    ConnectedLiquidColumnGeometry geometry, ConnectedLiquidColumnState state) noexcept {
    if (!isPositiveFinite(geometry.columnAreaSquareMeters) || !isPositiveFinite(geometry.passageAreaSquareMeters) ||
        !isPositiveFinite(geometry.passageLengthMeters) || !isPositiveFinite(geometry.passageTopMeters) ||
        !isPositiveFinite(geometry.densityKilogramsPerCubicMeter) || !isPositiveFinite(geometry.gravityMetersPerSecondSquared) ||
        !isPositiveFinite(state.leftVolumeCubicMeters) || !isPositiveFinite(state.rightVolumeCubicMeters) ||
        !std::isfinite(state.leftToRightFlowCubicMetersPerSecond) ||
        !std::isfinite(state.accumulatedHeatJoules) || state.accumulatedHeatJoules < 0.0) {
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
    // With nonnegative resistance the inviscid amplitude bounds the excursion of both surfaces.
    const double lowestSurfaceMeters = 0.5 * (combinedHeightMeters - headAmplitudeMeters);
    if (!isPositiveFinite(liquidLengthOverAreaPerMeter) || !isPositiveFinite(angularFrequencyRadiansPerSecond) ||
        !std::isfinite(lowestSurfaceMeters) || lowestSurfaceMeters <= geometry.passageTopMeters) {
        return std::nullopt;
    }
    const auto resistance = computePassageResistance(geometry);
    if (!resistance) {
        return std::nullopt;
    }
    return ConnectedColumnMotion{
        leftHeightMeters, rightHeightMeters, liquidLengthOverAreaPerMeter, angularFrequencyRadiansPerSecond, *resistance,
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
    const double fluidInertia = geometry.densityKilogramsPerCubicMeter * motion->liquidLengthOverAreaPerMeter;
    if (!isPositiveFinite(fluidInertia)) {
        return std::nullopt;
    }

    // Equal areas keep the combined liquid length constant. The excess volume and flow then form an oscillator.
    const double excessVolume = 0.5 * (state.leftVolumeCubicMeters - state.rightVolumeCubicMeters);
    const double dampingRate = motion->passageResistancePascalSecondsPerCubicMeter / fluidInertia;
    const auto advanced = dampedOscillator::advanceDampedOscillator(
        {excessVolume, -state.leftToRightFlowCubicMetersPerSecond}, frequency, dampingRate, stepSeconds);
    if (!advanced) {
        return std::nullopt;
    }
    const double transferredVolume = excessVolume - advanced->displacement;
    const double nextFlow = -advanced->displacementRatePerSecond;
    double heatGenerated = 0.0;
    if (dampingRate > 0.0) {
        // Work against RQ integrates to the loss of mechanical energy above the equal-level state.
        const double previousFlow = state.leftToRightFlowCubicMetersPerSecond;
        const double previousHeightEnergyScale = frequency * excessVolume;
        const double nextHeightEnergyScale = frequency * advanced->displacement;
        const double relativeEnergyLoss = (previousFlow - nextFlow) * (previousFlow + nextFlow) +
            (transferredVolume * frequency) * (previousHeightEnergyScale + nextHeightEnergyScale);
        const double previousEnergyScale = previousFlow * previousFlow + previousHeightEnergyScale * previousHeightEnergyScale;
        // Permit rounding at the ends of the step where the analytical loss approaches zero.
        constexpr double roundoffTolerance = 32.0 * std::numeric_limits<double>::epsilon();
        if (!std::isfinite(previousEnergyScale) || !std::isfinite(relativeEnergyLoss) ||
            relativeEnergyLoss < -roundoffTolerance * previousEnergyScale) {
            return std::nullopt;
        }
        heatGenerated = (0.5 * fluidInertia) * std::max(0.0, relativeEnergyLoss);
    }
    // Mungan and Sheldon-Coulson (2021), §2: each outgoing volume is the other column's incoming volume.
    const ConnectedLiquidColumnState next{
        state.leftVolumeCubicMeters - transferredVolume,
        state.rightVolumeCubicMeters + transferredVolume,
        nextFlow,
        state.accumulatedHeatJoules + heatGenerated,
    };
    if (!isPositiveFinite(next.leftVolumeCubicMeters) || !isPositiveFinite(next.rightVolumeCubicMeters) ||
        !std::isfinite(next.leftToRightFlowCubicMetersPerSecond) || !std::isfinite(next.accumulatedHeatJoules)) {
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
    const double power = (motion->passageResistancePascalSecondsPerCubicMeter * flow) * flow;
    if (!pressure || !isPositiveFinite(totalMass) || !std::isfinite(gravitationalEnergy) ||
        !std::isfinite(kineticEnergy) || !isPositiveFinite(periodSeconds) || !std::isfinite(power)) {
        return std::nullopt;
    }
    return ConnectedLiquidColumnReadings{
        motion->leftHeightMeters, motion->rightHeightMeters, *pressure, totalMass, gravitationalEnergy, kineticEnergy,
        periodSeconds, power,
    };
}

} // namespace derivean::simulation::connectedLiquidColumns
