#pragma once

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::brittleDiscontinuity {

// Tile-hoisted plane geometry and trigonometric constants for zero-overhead Okada & crushed-zone halo queries.
struct PreparedShearDiscontinuityPlane {
    ShearDiscontinuityPlane plane{};
    glm::dvec3 centerUnitDirection{0.0, 1.0, 0.0};
    glm::dvec3 planeNormalUnit{0.0, 1.0, 0.0};
    double clampedDipRadians = 0.0;
    double sineDipAngle = 0.0;
    double cosineDipAngle = 1.0;
    double cotangentDipAngle = 0.0;
    double inverseCosineDipAngle = 1.0;
    double tangentDipAngle = 0.0;
    double safeLowerDepthMeters = 0.0;
    double elasticModulusRatio = 0.5;
    double halfStrikeLengthMeters = 0.0;
    double downDipWidthCosineMeters = 0.0;
    double haloSupportHalfWidthMeters = 1.0;
    double normalHaloPlateauMeters = 0.0;
    double strikeHaloPlateauMeters = 0.0;
    double strikeHaloCutoffMeters = 0.0;
    bool hasValidDimensions = false;
    bool isNonVerticalDip = true;
};

[[nodiscard]] inline PreparedShearDiscontinuityPlane prepareShearDiscontinuityPlane(
    const ShearDiscontinuityPlane& plane) noexcept {
    PreparedShearDiscontinuityPlane prepared{};
    prepared.plane = plane;
    prepared.centerUnitDirection = normalizeDirectionOrFallback(plane.centerOriginDirection, glm::dvec3{0.0, 1.0, 0.0});
    prepared.clampedDipRadians = std::clamp(plane.dipAngleRadians, 1.0e-4, 0.5 * std::numbers::pi);
    prepared.sineDipAngle = std::sin(prepared.clampedDipRadians);
    prepared.cosineDipAngle = std::cos(prepared.clampedDipRadians);
    prepared.cotangentDipAngle = prepared.cosineDipAngle / prepared.sineDipAngle;
    prepared.isNonVerticalDip = std::abs(prepared.cosineDipAngle) > verticalDipCosineSwitchThreshold;
    if (prepared.isNonVerticalDip) {
        prepared.inverseCosineDipAngle = 1.0 / prepared.cosineDipAngle;
        prepared.tangentDipAngle = prepared.sineDipAngle * prepared.inverseCosineDipAngle;
    }
    prepared.safeLowerDepthMeters =
        std::max(plane.lowerEdgeDepthMeters, plane.downDipWidthMeters * prepared.sineDipAngle);
    const double clampedPoissonRatio =
        std::clamp(plane.poissonRatio, minimumElasticPoissonRatio, maximumElasticPoissonRatio);
    prepared.elasticModulusRatio = 1.0 - 2.0 * clampedPoissonRatio;
    prepared.halfStrikeLengthMeters = 0.5 * plane.strikeLengthMeters;
    prepared.downDipWidthCosineMeters = plane.downDipWidthMeters * prepared.cosineDipAngle;
    prepared.haloSupportHalfWidthMeters =
        std::max(plane.crushedZoneHalfWidthMeters, 1.0) * crushedZoneSupportWidthMultiplier;
    prepared.normalHaloPlateauMeters = 0.25 * plane.crushedZoneHalfWidthMeters;
    prepared.strikeHaloPlateauMeters =
        std::max(0.0, prepared.halfStrikeLengthMeters - prepared.haloSupportHalfWidthMeters);
    prepared.strikeHaloCutoffMeters = prepared.halfStrikeLengthMeters + prepared.haloSupportHalfWidthMeters;
    prepared.hasValidDimensions = (plane.strikeLengthMeters > 0.0) && (plane.downDipWidthMeters > 0.0);

    const double rawSineDip = std::sin(plane.dipAngleRadians);
    const double rawCosineDip = std::cos(plane.dipAngleRadians);
    prepared.planeNormalUnit = normalizeDirectionOrFallback(plane.upDipHorizontalUnitDirection * rawSineDip -
                                                                plane.radialUpUnitDirection * rawCosineDip,
                                                            plane.upDipHorizontalUnitDirection);
    return prepared;
}

} // namespace derivean::engine::brittleDiscontinuity
