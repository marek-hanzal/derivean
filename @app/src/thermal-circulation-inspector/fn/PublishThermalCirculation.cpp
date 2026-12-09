#include "thermal-circulation-inspector/fn/PublishThermalCirculation.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

bool setInterfacePosition(Rml::ElementDocument& document, const char* identifier, double fraction) {
    auto* interface = document.GetElementById(identifier);
    if (interface == nullptr) {
        return false;
    }
    char position[32];
    std::snprintf(position, sizeof(position), "%.8f%%", 100.0 * fraction);
    return interface->SetProperty("left", position);
}

} // namespace

bool publishThermalCirculation(Rml::ElementDocument& document,
    const simulation::thermalCirculation::ThermalCirculationLoop& loop,
    const simulation::thermalCirculation::ThermalCirculationReadings& readings,
    double leftTemperatureKelvin, double rightTemperatureKelvin) {
    auto* diagram = document.GetElementById("circulation-diagram");
    const double returnFraction = readings.signedInterfaceTravelMeters / loop.returnLengthMeters;
    if (diagram == nullptr || !setInterfacePosition(document, "circulation-upper-interface", 0.5 + returnFraction) ||
        !setInterfacePosition(document, "circulation-lower-interface", 0.5 - returnFraction)) {
        return false;
    }
    const double speed = readings.upwardSpeedInLeftLegMetersPerSecond;
    const bool leftRises = speed > 0.0;
    const bool rightRises = speed < 0.0;
    diagram->SetClass("circulation-left-warmer", leftTemperatureKelvin > rightTemperatureKelvin);
    diagram->SetClass("circulation-right-warmer", rightTemperatureKelvin > leftTemperatureKelvin);
    setDocumentElementText(document, "circulation-left-direction", leftRises ? "↑" : rightRises ? "↓" : "");
    setDocumentElementText(document, "circulation-right-direction", leftRises ? "↓" : rightRises ? "↑" : "");
    setDocumentElementText(document, "circulation-direction", leftRises ? "Left rises" : rightRises ? "Right rises" : "At rest");

    setDocumentElementNumber(document, "circulation-left-temperature", "%.1f K", leftTemperatureKelvin);
    setDocumentElementNumber(document, "circulation-right-temperature", "%.1f K", rightTemperatureKelvin);
    setDocumentElementNumber(document, "circulation-left-density", "%.2f kg/m³", loop.leftDensityKilogramsPerCubicMeter);
    setDocumentElementNumber(document, "circulation-right-density", "%.2f kg/m³", loop.rightDensityKilogramsPerCubicMeter);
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
