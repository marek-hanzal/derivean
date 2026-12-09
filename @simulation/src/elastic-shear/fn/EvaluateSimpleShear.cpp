#include "elastic-shear/fn/EvaluateSimpleShear.hpp"

#include <cmath>

namespace derivean::simulation::elasticShear {

std::optional<SimpleShearResponse> evaluateSimpleShear(SimpleShearInput input) noexcept {
    if (!std::isfinite(input.planeSeparationMeters) || input.planeSeparationMeters <= 0.0 ||
        !std::isfinite(input.loadedAreaSquareMeters) || input.loadedAreaSquareMeters <= 0.0 ||
        !std::isfinite(input.shearModulusPascals) || input.shearModulusPascals <= 0.0 ||
        !std::isfinite(input.tangentialForceNewtons)) {
        return std::nullopt;
    }

    const double shearStressPascals = input.tangentialForceNewtons / input.loadedAreaSquareMeters;
    const double shearStrain = shearStressPascals / input.shearModulusPascals;
    const double lateralDisplacementMeters = shearStrain * input.planeSeparationMeters;
    const double elasticEnergyJoules = (input.tangentialForceNewtons * 0.5) * lateralDisplacementMeters;
    if (!std::isfinite(elasticEnergyJoules)) {
        return std::nullopt;
    }
    return SimpleShearResponse{shearStressPascals, shearStrain, lateralDisplacementMeters, elasticEnergyJoules};
}

} // namespace derivean::simulation::elasticShear
