#include "thermal-buoyancy-inspector/fn/PublishThermalBuoyancy.hpp"

#include "submerged-buoyancy/fn/ComputeSubmergedBuoyancy.hpp"
#include "thermal-expansion/fn/ComputeThermalDensityChange.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

namespace derivean::application::ui {

bool publishThermalBuoyancy(Rml::ElementDocument& document,
    const ThermalBuoyancyReference& reference, double sampleTemperatureKelvin) {
    const auto densityDifference = simulation::thermalExpansion::computeThermalDensityChangeKilogramsPerCubicMeter(
        reference.ambientDensityKilogramsPerCubicMeter, reference.volumetricThermalExpansionPerKelvin,
        reference.ambientTemperatureKelvin, sampleTemperatureKelvin);
    if (!densityDifference) {
        return false;
    }
    const auto forces = simulation::submergedBuoyancy::computeSubmergedBuoyancy(
        reference.ambientDensityKilogramsPerCubicMeter, *densityDifference,
        reference.cellSideMeters * reference.cellSideMeters, reference.cellSideMeters, reference.gravityMetersPerSecondSquared);
    auto* sample = document.GetElementById("buoyancy-sample");
    if (!forces || sample == nullptr) {
        return false;
    }

    const double upwardForce = forces->netUpwardForceNewtons;
    sample->SetClass("buoyancy-sample-rise", upwardForce > 0.0);
    sample->SetClass("buoyancy-sample-sink", upwardForce < 0.0);
    setDocumentElementText(document, "buoyancy-direction",
        upwardForce > 0.0 ? "↑ Outward" : upwardForce < 0.0 ? "↓ Inward" : "Balanced");
    setDocumentElementNumber(document, "buoyancy-sample-temperature", "%.1f K", sampleTemperatureKelvin);
    setDocumentElementNumber(document, "buoyancy-sample-density", "%.2f kg/m³",
        reference.ambientDensityKilogramsPerCubicMeter + *densityDifference);
    setDocumentElementNumber(document, "buoyancy-pressure-difference", "%.2f kPa", forces->pressureDifferencePascals / 1000.0);
    setDocumentElementNumber(document, "buoyancy-pressure-force", "%.2f kN", forces->upwardPressureForceNewtons / 1000.0);
    setDocumentElementNumber(document, "buoyancy-weight", "%.2f kN", forces->downwardWeightNewtons / 1000.0);
    setDocumentElementNumber(document, "buoyancy-net-force", upwardForce == 0.0 ? "%.2f kN" : "%+.2f kN",
        upwardForce == 0.0 ? 0.0 : upwardForce / 1000.0);
    return true;
}

} // namespace derivean::application::ui
