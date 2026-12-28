#pragma once

#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::regionalLandscape {

// Optional landing-zone spatial focus window scoping 16 m mesoscale stratified refinement with a C^2 quintic smooth
// handoff back to the ~500 m regional surface across [innerFullRadiusMeters, outerHandoffRadiusMeters].
// When active == false, 16 m mesoscale refinement is planet-global (observer-independent) within the fine filter band.
struct MesoscaleFocusDomain {
    bool active = false;
    glm::dvec3 centerUnitDirection{0.0, 1.0, 0.0};
    double innerFullRadiusMeters = 8'000.0;
    double outerHandoffRadiusMeters = 12'000.0;
};

struct MesoscaleFocusHandoffEvaluation {
    double weight = 1.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
};

[[nodiscard]] inline MesoscaleFocusHandoffEvaluation evaluateMesoscaleFocusHandoffWeightAndGradient(
    const MesoscaleFocusDomain& focusDomain, const glm::dvec3& unitDirection, double planetRadiusMeters) noexcept {
    if (!focusDomain.active) {
        return {};
    }
    const double safeRadius = std::max(planetRadiusMeters, 10'000.0);
    const double dotProduct = std::clamp(glm::dot(unitDirection, focusDomain.centerUnitDirection), -1.0, 1.0);
    const double arcDistanceMeters = std::acos(dotProduct) * safeRadius;
    const double innerRadius = std::max(focusDomain.innerFullRadiusMeters, 0.0);
    const double outerRadius = std::max(focusDomain.outerHandoffRadiusMeters, innerRadius + 1.0);
    if (arcDistanceMeters <= innerRadius) {
        return {.weight = 1.0, .gradientEastNorth = {0.0, 0.0}};
    }
    if (arcDistanceMeters >= outerRadius) {
        return {.weight = 0.0, .gradientEastNorth = {0.0, 0.0}};
    }
    const double span = outerRadius - innerRadius;
    const double fraction = (arcDistanceMeters - innerRadius) / span;
    const double weight = 1.0 - fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const double derivativeWithRadius = -(30.0 * fraction * fraction * (1.0 - fraction) * (1.0 - fraction)) / span;
    const glm::dvec3 outwardTangent = unitDirection * dotProduct - focusDomain.centerUnitDirection;
    const double outwardLength = glm::length(outwardTangent);
    glm::dvec2 gradientEastNorth{0.0, 0.0};
    if (outwardLength > 1.0e-12) {
        const glm::dvec3 outwardUnit = outwardTangent / outwardLength;
        glm::dvec3 eastUnit{1.0, 0.0, 0.0};
        glm::dvec3 northUnit{0.0, 1.0, 0.0};
        surfaceExplorer::detail::computeSphericalEastNorthAxes(unitDirection, eastUnit, northUnit);
        gradientEastNorth = {
            derivativeWithRadius * glm::dot(outwardUnit, eastUnit),
            derivativeWithRadius * glm::dot(outwardUnit, northUnit),
        };
    }
    return {.weight = weight, .gradientEastNorth = gradientEastNorth};
}

[[nodiscard]] inline double evaluateMesoscaleFocusHandoffWeight(const MesoscaleFocusDomain& focusDomain,
                                                                const glm::dvec3& unitDirection,
                                                                double planetRadiusMeters) noexcept {
    return evaluateMesoscaleFocusHandoffWeightAndGradient(focusDomain, unitDirection, planetRadiusMeters).weight;
}

} // namespace derivean::engine::regionalLandscape
