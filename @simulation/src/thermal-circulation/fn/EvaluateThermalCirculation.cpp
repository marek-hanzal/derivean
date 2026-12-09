#include "thermal-circulation/fn/EvaluateThermalCirculation.hpp"

#include "hydraulic-startup/fn/EvaluateHydraulicStartup.hpp"
#include "hydrostatic-head/fn/ComputeHydrostaticHeadPressure.hpp"
#include "plane-poiseuille-flow/fn/EvaluatePlanePoiseuilleFlow.hpp"
#include "thermal-circulation-advection/fn/EvaluateThermalCirculationThroughLegs.hpp"

#include <cmath>

namespace derivean::simulation::thermalCirculation {

std::optional<ThermalCirculationReadings> evaluateThermalCirculation(
    const ThermalCirculationLoop& loop, double elapsedSeconds
) noexcept {
    if (!std::isfinite(loop.legHeightMeters) || loop.legHeightMeters <= 0.0 ||
        !std::isfinite(loop.returnLengthMeters) || loop.returnLengthMeters <= 0.0 ||
        !std::isfinite(loop.leftDensityKilogramsPerCubicMeter) || loop.leftDensityKilogramsPerCubicMeter <= 0.0 ||
        !std::isfinite(loop.rightDensityKilogramsPerCubicMeter) || loop.rightDensityKilogramsPerCubicMeter <= 0.0) {
        return std::nullopt;
    }

    // Both density interfaces start in the middle of the horizontal returns. Each plug occupies half the loop.
    const double halfLoopLength = loop.legHeightMeters + loop.returnLengthMeters;
    const double channelArea = loop.channelWidthMeters * loop.gapMeters;
    const double halfLoopVolume = channelArea * halfLoopLength;
    const double mass = halfLoopVolume * (loop.leftDensityKilogramsPerCubicMeter + loop.rightDensityKilogramsPerCubicMeter);
    const double densityDifference = loop.rightDensityKilogramsPerCubicMeter - loop.leftDensityKilogramsPerCubicMeter;
    const double higherDensity = std::fmax(loop.leftDensityKilogramsPerCubicMeter, loop.rightDensityKilogramsPerCubicMeter);
    const auto referenceHead = hydrostaticHead::computeHydrostaticHeadPressurePascals(
        higherDensity, loop.gravityMetersPerSecondSquared, loop.legHeightMeters);
    constexpr double unitPressurePascals = 1.0;
    const auto conductance = planePoiseuilleFlow::evaluatePlanePoiseuilleFlow({
        loop.gapMeters, 2.0 * halfLoopLength, loop.channelWidthMeters, loop.dynamicViscosityPascalSeconds, unitPressurePascals,
    });
    if (!referenceHead || !conductance || conductance->volumeFlowCubicMetersPerSecond <= 0.0 ||
        !std::isfinite(mass) || mass <= 0.0) {
        return std::nullopt;
    }
    const double pressure = *referenceHead * (densityDifference / higherDensity);
    const double inertance = (mass / channelArea) / channelArea;
    const double resistance = unitPressurePascals / conductance->volumeFlowCubicMetersPerSecond;
    const auto motion = hydraulicStartup::evaluateHydraulicStartup(pressure, inertance, resistance, elapsedSeconds);
    if (!motion) {
        return std::nullopt;
    }
    const double travel = motion->transportedVolumeCubicMeters / channelArea;
    const double speed = motion->volumeFlowCubicMetersPerSecond / channelArea;
    if (!std::isfinite(speed)) {
        return std::nullopt;
    }
    if (std::abs(travel) > 0.5 * loop.returnLengthMeters) {
        return evaluateThermalCirculationThroughLegs(loop, {channelArea, mass, pressure, inertance, resistance}, elapsedSeconds);
    }

    // One plug's center of mass rises by travel × height / half length, while the other falls by the same amount.
    const double centerOfMassRise = travel * (loop.legHeightMeters / halfLoopLength);
    const double releasedEnergy = (halfLoopVolume * densityDifference) * loop.gravityMetersPerSecondSquared * centerOfMassRise;
    if (!std::isfinite(releasedEnergy)) {
        return std::nullopt;
    }
    return ThermalCirculationReadings{pressure, speed, travel, 0.0, mass, releasedEnergy, motion->kineticEnergyJoules, motion->viscousHeatJoules};
}

} // namespace derivean::simulation::thermalCirculation
