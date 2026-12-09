#include "post-impact-melt-connection/fn/ComputePostImpactPressureLiquidEnthalpy.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

std::optional<double> computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(double pressurePascals) noexcept {
    // Monteux, Andrault & Samuel (2016), equations (10)–(13), F-peridotitic branch.
    constexpr double branchPressurePascals = 20.0e9;
    constexpr double maximumPressurePascals = 140.0e9;
    if (!(pressurePascals >= 0.0 && pressurePascals <= maximumPressurePascals)) return std::nullopt;
    const auto meltingTemperature = [pressurePascals](double kelvin, double pressureScalePascals, double exponent) {
        return kelvin * std::pow(1.0 + pressurePascals / pressureScalePascals, 1.0 / exponent);
    };
    auto silicate = coolingMaterials.front();
    if (pressurePascals <= branchPressurePascals) {
        silicate.fusion.solidusKelvin = meltingTemperature(1661.2, 1.336e9, 7.437);
        silicate.fusion.liquidusKelvin = meltingTemperature(1982.1, 6.594e9, 5.374);
    } else {
        silicate.fusion.solidusKelvin = meltingTemperature(2081.8, 101.69e9, 1.226);
        silicate.fusion.liquidusKelvin = meltingTemperature(78.74, 4.054e6, 2.44);
    }
    return mixtureCooling::computeConstituentSpecificEnthalpyJoulesPerKilogram(silicate,
        {silicate.fusion.liquidusKelvin, 1.0}, enthalpyReferenceTemperatureKelvin);
}

} // namespace derivean::simulation::postImpact
