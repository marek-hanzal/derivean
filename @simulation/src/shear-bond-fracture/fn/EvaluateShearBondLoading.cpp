#include "shear-bond-fracture/fn/EvaluateShearBondLoading.hpp"

#include "elastic-shear/fn/EvaluateSimpleShear.hpp"

#include <cmath>

namespace derivean::simulation::shearBondFracture {

std::optional<ShearBondLoading> evaluateShearBondLoading(double displacementMeters, double planeSeparationMeters,
    double areaSquareMeters, double shearModulusPascals, double fractureEnergyJoulesPerSquareMeter) noexcept {
    const auto positiveFinite = [](double value) { return value > 0.0 && std::isfinite(value); };
    if (!std::isfinite(displacementMeters) || !positiveFinite(planeSeparationMeters) || !positiveFinite(areaSquareMeters) ||
        !positiveFinite(shearModulusPascals) || !positiveFinite(fractureEnergyJoulesPerSquareMeter)) {
        return std::nullopt;
    }
    const double separationWork = fractureEnergyJoulesPerSquareMeter * areaSquareMeters;
    const double stiffness = shearModulusPascals * (areaSquareMeters / planeSeparationMeters);
    if (!positiveFinite(separationWork) || !positiveFinite(stiffness)) return std::nullopt;
    const double criticalDisplacement = std::sqrt(separationWork / (0.5 * stiffness));
    if (!positiveFinite(criticalDisplacement)) return std::nullopt;
    if (std::abs(displacementMeters) >= criticalDisplacement) return ShearBondLoading{separationWork, 0.0, separationWork};

    const auto elastic = elasticShear::evaluateSimpleShear({planeSeparationMeters, areaSquareMeters, shearModulusPascals,
        stiffness * displacementMeters});
    if (!elastic) return std::nullopt;
    return ShearBondLoading{elastic->elasticEnergyJoules, elastic->elasticEnergyJoules, 0.0};
}

} // namespace derivean::simulation::shearBondFracture
