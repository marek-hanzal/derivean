#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/fn/EvaluateLocalFlowCollisionInvalidation.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::engine::surfaceExplorer {

struct LocalSignedDistanceFieldChartTransform {
    glm::dvec3 bodyOriginChartMeters{0.0, 0.0, 0.0};
    double bodyRotationAroundUpRadians = 0.0;
    double cosineRotation = 1.0;
    double sineRotation = 0.0;
    bool isIdentity = true;
    bool valid = false;

    [[nodiscard]] glm::dvec3 rotateDirectionToCurrentChart(glm::dvec3 fieldDirection) const noexcept {
        if (isIdentity) {
            return fieldDirection;
        }
        return {
            fieldDirection.x * cosineRotation + fieldDirection.z * sineRotation,
            fieldDirection.y,
            -fieldDirection.x * sineRotation + fieldDirection.z * cosineRotation,
        };
    }
};

[[nodiscard]] inline LocalSignedDistanceFieldChartTransform makeIdentityLocalSignedDistanceChartTransform(
    const LocalSignedDistanceCollisionField& field) noexcept {
    return LocalSignedDistanceFieldChartTransform{
        .bodyOriginChartMeters = field.originChartMeters,
        .bodyRotationAroundUpRadians = 0.0,
        .cosineRotation = 1.0,
        .sineRotation = 0.0,
        .isIdentity = true,
        .valid = true,
    };
}

// Retains and rigidly reprojects a live same-planet 3D SDF bubble across minor chart re-anchor shifts, benign overlay
// ticks while a fresh GPU readback is in flight, and tight margin excursions so live gameplay never drops to 2.5D.
[[nodiscard]] inline bool tryResolveRetainedLocalSignedDistanceField(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief,
    const std::shared_ptr<const LocalSignedDistanceCollisionField>& field, double radiusMeters, glm::dvec3 feetMeters,
    LocalSignedDistanceFieldChartTransform& transformOut) noexcept {
    transformOut = {};
    if (explorer.flying || !field || !field->isReady()) {
        return false;
    }
    if (field->planetRadiusMeters > 0.0 && std::abs(field->planetRadiusMeters - radiusMeters) > 1.0) {
        return false;
    }
    const auto [expectedSourceMatterRevision, ignoredOverlayRevision] =
        computeLocalSignedDistanceCollisionRevisionPair(explorer, relief, radiusMeters, feetMeters);
    static_cast<void>(ignoredOverlayRevision);
    if (field->sourceMatterRevision != expectedSourceMatterRevision) {
        return false;
    }
    constexpr double minimumSamePlanetReanchorDot = 0.999;
    if (glm::dot(field->chartUp, explorer.up) < minimumSamePlanetReanchorDot) {
        return false;
    }

    const glm::dvec3 feetInFieldChart =
        field->transformChartPointToFieldFrame(feetMeters, explorer.up, explorer.east, explorer.south);
    const glm::dvec3 headInFieldChart =
        feetInFieldChart + glm::dvec3{0.0, static_cast<double>(surfacePlayerClearanceMeters), 0.0};
    constexpr double retainedPhysicalMarginMeters = 0.25;
    if (!field->containsChartPoint(feetInFieldChart, retainedPhysicalMarginMeters) ||
        !field->containsChartPoint(headInFieldChart, retainedPhysicalMarginMeters)) {
        return false;
    }

    if (glm::dot(field->chartUp, explorer.up) >= 1.0 - 1.0e-12 &&
        glm::dot(field->chartEast, explorer.east) >= 1.0 - 1.0e-12) {
        transformOut = makeIdentityLocalSignedDistanceChartTransform(*field);
        return true;
    }

    const double safeRadiusMeters = field->planetRadiusMeters > 1.0 ? field->planetRadiusMeters : radiusMeters;
    const glm::dvec3 fieldSouth = glm::cross(field->chartEast, field->chartUp);
    const glm::dvec3 plusEastDirection =
        glm::normalize(field->chartUp + field->chartEast * ((feetInFieldChart.x + 1.0) / safeRadiusMeters) +
                       fieldSouth * (feetInFieldChart.z / safeRadiusMeters));
    const double denominator = glm::dot(plusEastDirection, explorer.up);
    if (denominator <= 1.0e-6) {
        return false;
    }
    const double plusEastChartX = safeRadiusMeters * glm::dot(plusEastDirection, explorer.east) / denominator;
    const double plusEastChartZ = safeRadiusMeters * glm::dot(plusEastDirection, explorer.south) / denominator;
    const double deltaEastMeters = plusEastChartX - feetMeters.x;
    const double deltaSouthMeters = plusEastChartZ - feetMeters.z;
    if (std::hypot(deltaEastMeters, deltaSouthMeters) <= 1.0e-6) {
        return false;
    }
    const double rotationRadians = std::atan2(-deltaSouthMeters, deltaEastMeters);
    const double cosineRotation = std::cos(rotationRadians);
    const double sineRotation = std::sin(rotationRadians);
    const glm::dvec3 offsetFromOrigin = feetInFieldChart - field->originChartMeters;
    const glm::dvec3 rotatedOffset{
        offsetFromOrigin.x * cosineRotation + offsetFromOrigin.z * sineRotation,
        offsetFromOrigin.y,
        -offsetFromOrigin.x * sineRotation + offsetFromOrigin.z * cosineRotation,
    };
    transformOut = LocalSignedDistanceFieldChartTransform{
        .bodyOriginChartMeters = feetMeters - rotatedOffset,
        .bodyRotationAroundUpRadians = rotationRadians,
        .cosineRotation = cosineRotation,
        .sineRotation = sineRotation,
        .isIdentity = false,
        .valid = true,
    };
    return true;
}

} // namespace derivean::engine::surfaceExplorer
