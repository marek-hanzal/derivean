#include "thermal-circulation-inspector/fn/PublishThermalCirculation.hpp"

#include "thermal-circulation-advection/fn/MeasureThermalCirculationLeg.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

bool setFraction(Rml::ElementDocument& document, const char* identifier, const char* property, double fraction) {
    auto* element = document.GetElementById(identifier);
    if (element == nullptr) {
        return false;
    }
    char position[32];
    std::snprintf(position, sizeof(position), "%.8f%%", 100.0 * fraction);
    return element->SetProperty(property, position);
}

} // namespace

bool publishThermalCirculation(Rml::ElementDocument& document,
    const simulation::thermalCirculation::ThermalCirculationLoop& loop,
    const simulation::thermalCirculation::ThermalCirculationReadings& readings,
    double leftTemperatureKelvin, double rightTemperatureKelvin) {
    auto* diagram = document.GetElementById("circulation-diagram");
    const double returnFraction = std::clamp(readings.signedInterfaceTravelMeters / loop.returnLengthMeters, -0.5, 0.5);
    const double incomingFraction = readings.incomingPlugLegVolumeFraction;
    if (diagram == nullptr || !setFraction(document, "circulation-upper-interface", "left", 0.5 + returnFraction) ||
        !setFraction(document, "circulation-lower-interface", "left", 0.5 - returnFraction) ||
        !setFraction(document, "circulation-left-incoming", "height", incomingFraction) ||
        !setFraction(document, "circulation-right-incoming", "height", incomingFraction)) {
        return false;
    }
    const double speed = readings.upwardSpeedInLeftLegMetersPerSecond;
    const bool leftRises = speed > 0.0;
    const bool rightRises = speed < 0.0;
    diagram->SetClass("circulation-left-warmer", leftTemperatureKelvin > rightTemperatureKelvin);
    diagram->SetClass("circulation-right-warmer", rightTemperatureKelvin > leftTemperatureKelvin);
    diagram->SetClass("circulation-interfaces-in-legs", incomingFraction > 0.0);
    setDocumentElementText(document, "circulation-left-direction", leftRises ? "↑" : rightRises ? "↓" : "");
    setDocumentElementText(document, "circulation-right-direction", leftRises ? "↓" : rightRises ? "↑" : "");
    setDocumentElementText(document, "circulation-direction", leftRises ? "Left rises" : rightRises ? "Right rises" : "At rest");

    const auto left = simulation::thermalCirculation::measureThermalCirculationLeg(leftTemperatureKelvin, rightTemperatureKelvin,
        loop.leftDensityKilogramsPerCubicMeter, loop.rightDensityKilogramsPerCubicMeter, incomingFraction);
    const auto right = simulation::thermalCirculation::measureThermalCirculationLeg(rightTemperatureKelvin, leftTemperatureKelvin,
        loop.rightDensityKilogramsPerCubicMeter, loop.leftDensityKilogramsPerCubicMeter, incomingFraction);
    if (!left || !right) {
        return false;
    }
    setDocumentElementNumber(document, "circulation-left-temperature", "%.1f K", left->meanTemperatureKelvin);
    setDocumentElementNumber(document, "circulation-right-temperature", "%.1f K", right->meanTemperatureKelvin);
    setDocumentElementNumber(document, "circulation-left-density", "%.2f kg/m³", left->meanDensityKilogramsPerCubicMeter);
    setDocumentElementNumber(document, "circulation-right-density", "%.2f kg/m³", right->meanDensityKilogramsPerCubicMeter);
    setDocumentElementNumber(document, "circulation-head", "%+.1f Pa", readings.drivingPressurePascals);
    setDocumentElementNumber(document, "circulation-speed", "%.3f µm/s", std::abs(speed) * 1e6);
    setDocumentElementNumber(document, "circulation-travel", "%.2f cm", std::abs(readings.signedInterfaceTravelMeters) * 100.0);
    setDocumentElementNumber(document, "circulation-mass", "%.4f kg", readings.massKilograms);
    setDocumentElementNumber(document, "circulation-gravity-energy", "%.3e J", readings.releasedGravitationalEnergyJoules);
    setDocumentElementNumber(document, "circulation-motion-energy", "%.3e J", readings.kineticEnergyJoules);
    setDocumentElementNumber(document, "circulation-viscous-heat", "%.3e J", readings.viscousHeatJoules);
    setDocumentElementNumber(document, "circulation-energy-residual", "%+.2e J",
        readings.releasedGravitationalEnergyJoules - (readings.kineticEnergyJoules + readings.viscousHeatJoules));
    return true;
}

} // namespace derivean::application::ui
