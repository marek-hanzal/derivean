#include "post-impact-melt-connection/fn/ComputePostImpactPressureLiquidEnthalpy.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"

#include "post-impact-pressure-phase/fn/ComputePostImpactPressurePhase.hpp"

namespace derivean::simulation::postImpact {

std::optional<double> computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(double pressurePascals) noexcept {
    const auto phase = computePostImpactPressurePhase(pressurePascals);
    if (!phase) {
        return std::nullopt;
    }
    auto silicate = coolingMaterials.front();
    silicate.fusion = *phase;
    return mixtureCooling::computeConstituentSpecificEnthalpyJoulesPerKilogram(
        silicate, {silicate.fusion.liquidusKelvin, 1.0}, enthalpyReferenceTemperatureKelvin);
}

} // namespace derivean::simulation::postImpact
