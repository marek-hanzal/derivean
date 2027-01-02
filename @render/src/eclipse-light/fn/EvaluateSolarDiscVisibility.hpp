#pragma once

#include "eclipse-light/schema/EclipseGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::render::world {

namespace detail {

[[nodiscard]] inline double evaluateAngularCircularSegmentArea(double radius, double chordOffset) noexcept {
    const double cosineHalfAngle = std::clamp(chordOffset / radius, -1.0, 1.0);
    const double halfAngle = std::acos(cosineHalfAngle);
    return radius * radius * (halfAngle - std::sin(halfAngle) * cosineHalfAngle);
}

} // namespace detail

// Evaluates the continuous unoccluded solar-disc visibility fraction [0.0, 1.0] for an arbitrary spherical occulter
// (planet eclipsing Moon, or Moon eclipsing Sun at a planet surface point), matching SolarDiscVisibility.slang.
[[nodiscard]] inline double evaluateVisibleSolarDiscFractionDouble(const glm::dvec3& vectorToSun, double sunRadius,
                                                                   const glm::dvec3& vectorToOcculter,
                                                                   double occulterRadius) noexcept {
    const double sunDistance = glm::length(vectorToSun);
    const double occulterDistance = glm::length(vectorToOcculter);
    if (!(sunRadius > 0.0) || !(occulterRadius > 0.0) || !(sunDistance > sunRadius) ||
        !(occulterDistance > occulterRadius)) {
        return 1.0;
    }
    if (occulterDistance >= sunDistance || glm::dot(vectorToSun, vectorToOcculter) <= 0.0) {
        return 1.0;
    }

    const glm::dvec3 solarDirectionUnit = vectorToSun / sunDistance;
    const glm::dvec3 occulterDirectionUnit = vectorToOcculter / occulterDistance;
    const double solarAngularRadiusRadians = std::asin(std::clamp(sunRadius / sunDistance, 0.0, 1.0));
    const double occulterAngularRadiusRadians = std::asin(std::clamp(occulterRadius / occulterDistance, 0.0, 1.0));
    const double separationRadians = std::atan2(glm::length(glm::cross(solarDirectionUnit, occulterDirectionUnit)),
                                                glm::dot(solarDirectionUnit, occulterDirectionUnit));
    if (separationRadians >= solarAngularRadiusRadians + occulterAngularRadiusRadians) {
        return 1.0;
    }
    if (occulterAngularRadiusRadians >= separationRadians + solarAngularRadiusRadians) {
        return 0.0;
    }
    const double scaledOcculterRadius = occulterAngularRadiusRadians / solarAngularRadiusRadians;
    if (solarAngularRadiusRadians >= separationRadians + occulterAngularRadiusRadians) {
        return std::clamp(1.0 - scaledOcculterRadius * scaledOcculterRadius, 0.0, 1.0);
    }
    const double scaledSeparation = separationRadians / solarAngularRadiusRadians;
    const double solarChordOffset =
        0.5 * (scaledSeparation + (1.0 - scaledOcculterRadius * scaledOcculterRadius) / scaledSeparation);
    const double overlapArea =
        detail::evaluateAngularCircularSegmentArea(1.0, solarChordOffset) +
        detail::evaluateAngularCircularSegmentArea(scaledOcculterRadius, scaledSeparation - solarChordOffset);
    return std::clamp(1.0 - overlapArea / std::numbers::pi, 0.0, 1.0);
}

// Evaluates the unoccluded solar-disc visibility [0.0, 1.0] at a point expressed in planet-radius units.
[[nodiscard]] inline double evaluatePlanetPointSolarEclipseVisibility(const glm::dvec3& pointInPlanetRadii,
                                                                      const EclipseGeometry& geometry) noexcept {
    const double sunRadius = static_cast<double>(geometry.sunCenterAndRadius.w);
    const double moonRadius = static_cast<double>(geometry.moonCenterAndRadius.w);
    if (!(sunRadius > 0.0) || !(moonRadius > 0.0)) {
        return 1.0;
    }
    const glm::dvec3 sunCenter{
        static_cast<double>(geometry.sunCenterAndRadius.x),
        static_cast<double>(geometry.sunCenterAndRadius.y),
        static_cast<double>(geometry.sunCenterAndRadius.z),
    };
    const glm::dvec3 moonCenter{
        static_cast<double>(geometry.moonCenterAndRadius.x),
        static_cast<double>(geometry.moonCenterAndRadius.y),
        static_cast<double>(geometry.moonCenterAndRadius.z),
    };
    return evaluateVisibleSolarDiscFractionDouble(sunCenter - pointInPlanetRadii, sunRadius,
                                                  moonCenter - pointInPlanetRadii, moonRadius);
}

} // namespace derivean::render::world
