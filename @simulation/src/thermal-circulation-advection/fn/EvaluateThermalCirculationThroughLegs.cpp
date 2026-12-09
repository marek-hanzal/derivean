#include "thermal-circulation-advection/fn/EvaluateThermalCirculationThroughLegs.hpp"

#include "damped-oscillator/fn/AdvanceDampedOscillator.hpp"
#include "hydraulic-startup/fn/EvaluateHydraulicStartup.hpp"
#include "hydraulic-startup/fn/FindHydraulicStartupTime.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::thermalCirculation {

std::optional<ThermalCirculationReadings> evaluateThermalCirculationThroughLegs(
    const ThermalCirculationLoop& loop, const ThermalCirculationHydraulics& hydraulics, double elapsedSeconds
) noexcept {
    const double pressure = std::abs(hydraulics.initialDrivingPressurePascals);
    const double inertia = hydraulics.inertanceKilogramsPerMeterToTheFourth;
    const double resistance = hydraulics.resistancePascalSecondsPerCubicMeter;
    const double area = hydraulics.channelAreaSquareMeters;
    const double returnHalfLength = 0.5 * loop.returnLengthMeters;
    const double legHalfVolume = (0.5 * loop.legHeightMeters) * area;
    const auto atCornerSeconds = hydraulicStartup::findHydraulicStartupTimeSeconds(pressure, inertia, resistance, returnHalfLength * area);
    if (!atCornerSeconds) {
        return std::nullopt;
    }
    const auto atCorner = hydraulicStartup::evaluateHydraulicStartup(pressure, inertia, resistance, *atCornerSeconds);
    const double stiffness = pressure / legHalfVolume;
    const double naturalFrequency = std::sqrt(stiffness / inertia);
    const double dampingRate = resistance / inertia;
    // Critical damping and stronger keep this release on the approach to equal column weights.
    // Weaker damping would need a continuation for flow reversal across a corner.
    if (!atCorner || !std::isfinite(stiffness) || 0.5 * dampingRate < naturalFrequency) {
        return std::nullopt;
    }

    // Both interfaces advance at the same speed. Each leg loses an equal length of its original fluid.
    // Integrated hydrostatic head is linear in the volume left to move to equal columns.
    const auto remaining = dampedOscillator::advanceDampedOscillator(
        {legHalfVolume, -atCorner->volumeFlowCubicMetersPerSecond}, naturalFrequency, dampingRate,
        std::max(0.0, elapsedSeconds - *atCornerSeconds));
    if (!remaining) {
        return std::nullopt;
    }
    const double remainingVolume = std::clamp(remaining->displacement, 0.0, legHalfVolume);
    const double volumeIntoLeg = legHalfVolume - remainingVolume;
    const double flow = -remaining->displacementRatePerSecond;
    const double remainingPressure = stiffness * remainingVolume;
    const double kineticEnergy = 0.5 * (inertia * flow) * flow;
    // The pressure head is linear over this interval, so trapezoidal work in volume is exact.
    const double mechanicalWork = (0.5 * pressure + 0.5 * remainingPressure) * volumeIntoLeg;
    const double viscousHeat = atCorner->viscousHeatJoules + atCorner->kineticEnergyJoules + (mechanicalWork - kineticEnergy);

    // Integrate the plug's occupied heights. Advancing into a leg removes the linear gain in elevation
    // at two ends, giving a quadratic correction in distance beyond the corner.
    const double travelIntoLeg = volumeIntoLeg / area;
    const double totalTravel = returnHalfLength + travelIntoLeg;
    const double elevationIntegral = loop.legHeightMeters * totalTravel - travelIntoLeg * travelIntoLeg;
    const double releasedEnergy = area * (std::abs(loop.rightDensityKilogramsPerCubicMeter - loop.leftDensityKilogramsPerCubicMeter) *
        loop.gravityMetersPerSecondSquared) * elevationIntegral;
    const double speed = flow / area;
    if (!std::isfinite(speed) || !std::isfinite(viscousHeat) || viscousHeat < 0.0 || !std::isfinite(releasedEnergy)) {
        return std::nullopt;
    }
    const double direction = std::copysign(1.0, hydraulics.initialDrivingPressurePascals);
    return ThermalCirculationReadings{
        direction * remainingPressure, direction * speed, direction * totalTravel,
        0.5 * (volumeIntoLeg / legHalfVolume), hydraulics.massKilograms, releasedEnergy, kineticEnergy, viscousHeat,
    };
}

} // namespace derivean::simulation::thermalCirculation
