#include "free-surface-crack-fill/fn/PrepareFreeSurfaceCrackFill.hpp"

#include "crack-fill-cooling/fn/EvaluateCrackFillCooling.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "silicate-elasticity/constant/ForsteriteThermalExpansion.hpp"
#include "unilateral-strip-contact/fn/EvaluateUnilateralStripContact.hpp"

#include <cmath>

namespace derivean::application::freeSurfaceCrackFill {

std::optional<FreeSurfaceCrackFill> prepareFreeSurfaceCrackFill(
    std::span<const simulation::thermoelasticRestraint::ThermoelasticSection> strip,
    std::span<const std::size_t> cutSections, const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint) {
    using namespace freeSurfaceLab;
    if (cutSections.empty()) return std::nullopt;
    // Place fill at the midpoint between stress-free closure and the previous proof pull.
    const double placementDisplacementMeters = restraint.restrainedContractionMeters / 2.0;
    const auto placement = simulation::unilateralStripContact::evaluateUnilateralStripContact(
        restraint.connectorStiffnessNewtonsPerMeter, restraint.stripStiffnessNewtonsPerMeter, placementDisplacementMeters);
    if (!placement || placement->totalGapMeters <= 0.0) return std::nullopt;

    FreeSurfaceCrackFill trial;
    // The series solve determines total opening. Equal gaps prescribe the positions of free fragments.
    trial.apertureMeters = placement->totalGapMeters / static_cast<double>(cutSections.size());
    trial.proofDisplacementMeters = restraint.restrainedContractionMeters - placementDisplacementMeters;
    trial.placementNeighborForceNewtons = placement->neighborAxialForceNewtons;
    trial.faces.reserve(cutSections.size());
    for (const std::size_t section : cutSections) {
        if (section >= strip.size()) return std::nullopt;
        const auto& sample = strip[section];
        const double wallTemperatureKelvin = columnProperties.material.phase.solidusKelvin + sample.freeMeanStrain /
            simulation::silicateElasticity::forsteriteLinearThermalExpansionPerKelvinAt1200Kelvin;
        trial.faces.push_back({sample.thicknessMeters * (channelGeometry.widthMeters / 2.0), wallTemperatureKelvin});
    }
    // The sister strip shares this section's unloaded thermal stress profile.
    trial.firstCutFreePeakTensionPascals = strip[cutSections.front()].freePeakTensionPascals;
    trial.capacityKilograms = simulation::crackFillCooling::crackFillCapacityKilograms(
        trial.faces, trial.apertureMeters, channelGeometry.densityKilogramsPerCubicMeter);
    if (!std::isfinite(trial.capacityKilograms) || trial.capacityKilograms <= 0.0) return std::nullopt;
    return trial;
}

} // namespace derivean::application::freeSurfaceCrackFill
