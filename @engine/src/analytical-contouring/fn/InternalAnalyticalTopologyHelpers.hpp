#pragma once

#include "analytical-contouring/constant/AnalyticalContouringConstants.hpp"
#include "analytical-contouring/fn/InternalSegmentIntervalOperations.hpp"
#include "analytical-contouring/schema/AnalyticalStratifiedField.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::analyticalContouring::detail {

struct ClosestSolidSurfaceSample {
    double signedDistanceMeters = std::numeric_limits<double>::infinity();
    glm::dvec3 outwardUnitNormal{0.0, 1.0, 0.0};
};

// Fourteen non-axis-aligned unit directions around the origin ordered with opposite full-octant corners first so
// exterior box faces exit on the first two probes while no coordinate-aligned or tilted internal seam escapes.
inline constexpr std::array<glm::dvec3, 14> topologicalProbeDirections{
    glm::dvec3{0.612372, 0.500000, 0.612372},   glm::dvec3{-0.612372, -0.500000, -0.612372},
    glm::dvec3{-0.612372, 0.500000, 0.612372},  glm::dvec3{0.612372, -0.500000, -0.612372},
    glm::dvec3{0.612372, -0.500000, 0.612372},  glm::dvec3{-0.612372, 0.500000, -0.612372},
    glm::dvec3{-0.612372, -0.500000, 0.612372}, glm::dvec3{0.612372, 0.500000, -0.612372},
    glm::dvec3{0.352941, 0.470588, 0.808824},   glm::dvec3{-0.352941, -0.470588, -0.808824},
    glm::dvec3{-0.808824, 0.588235, 0.000000},  glm::dvec3{0.808824, -0.588235, 0.000000},
    glm::dvec3{0.470588, 0.661765, -0.588235},  glm::dvec3{-0.470588, -0.661765, 0.588235},
};

[[nodiscard]] inline double evaluatePlaneDistanceRaw(const AnalyticalHalfSpacePlane& boundaryPlane,
                                                     glm::dvec3 queryPointMeters) noexcept {
    const glm::dvec3 unitNormal = normalizeAnalyticalNormal(boundaryPlane.outwardUnitNormal);
    return glm::dot(unitNormal, queryPointMeters - boundaryPlane.anchorPointMeters);
}

[[nodiscard]] inline double evaluateConvexSolidDistanceRaw(const AnalyticalConvexSolid& convexSolid,
                                                           glm::dvec3 queryPointMeters) noexcept {
    if (convexSolid.boundaryPlanes.empty()) {
        return std::numeric_limits<double>::infinity();
    }
    double maximumPlaneDistanceMeters = -std::numeric_limits<double>::infinity();
    for (const AnalyticalHalfSpacePlane& plane : convexSolid.boundaryPlanes) {
        maximumPlaneDistanceMeters =
            std::max(maximumPlaneDistanceMeters, evaluatePlaneDistanceRaw(plane, queryPointMeters));
    }
    return maximumPlaneDistanceMeters;
}

[[nodiscard]] inline double evaluateRawStratifiedDistanceMeters(const AnalyticalStratifiedField& stratifiedField,
                                                                glm::dvec3 queryPointMeters) noexcept {
    if (stratifiedField.solidBlocks.empty()) {
        return std::numeric_limits<double>::infinity();
    }
    double solidDistanceMeters = std::numeric_limits<double>::infinity();
    for (const AnalyticalConvexSolid& solidBlock : stratifiedField.solidBlocks) {
        solidDistanceMeters =
            std::min(solidDistanceMeters, evaluateConvexSolidDistanceRaw(solidBlock, queryPointMeters));
    }
    if (stratifiedField.voidCavities.empty()) {
        return solidDistanceMeters;
    }
    double voidUnionDistanceMeters = std::numeric_limits<double>::infinity();
    for (const AnalyticalConvexSolid& voidCavity : stratifiedField.voidCavities) {
        voidUnionDistanceMeters =
            std::min(voidUnionDistanceMeters, evaluateConvexSolidDistanceRaw(voidCavity, queryPointMeters));
    }
    return std::max(solidDistanceMeters, -voidUnionDistanceMeters);
}

[[nodiscard]] inline ClosestSolidSurfaceSample evaluateUnionSurfaceSample(
    const std::vector<AnalyticalConvexSolid>& solids, glm::dvec3 queryPointMeters) noexcept {
    ClosestSolidSurfaceSample bestSample{};
    for (const AnalyticalConvexSolid& solid : solids) {
        double blockDistanceMeters = -std::numeric_limits<double>::infinity();
        glm::dvec3 blockNormal{0.0, 1.0, 0.0};
        for (const AnalyticalHalfSpacePlane& plane : solid.boundaryPlanes) {
            const double planeDistance = evaluatePlaneDistanceRaw(plane, queryPointMeters);
            if (planeDistance > blockDistanceMeters) {
                blockDistanceMeters = planeDistance;
                blockNormal = normalizeAnalyticalNormal(plane.outwardUnitNormal);
            }
        }
        if (blockDistanceMeters < bestSample.signedDistanceMeters) {
            bestSample.signedDistanceMeters = blockDistanceMeters;
            bestSample.outwardUnitNormal = blockNormal;
        }
    }
    return bestSample;
}

[[nodiscard]] inline double estimateTouchingInteriorDepthMeters(const AnalyticalStratifiedField& stratifiedField,
                                                                glm::dvec3 queryPointMeters,
                                                                double fallbackNegativeDepthMeters) noexcept {
    double conservativeDepthMeters = -std::numeric_limits<double>::infinity();
    for (const AnalyticalConvexSolid& solidBlock : stratifiedField.solidBlocks) {
        if (evaluateConvexSolidDistanceRaw(solidBlock, queryPointMeters) > analyticalBoundaryEpsilonMeters) {
            continue;
        }
        double blockNonSeamMaximumMeters = -std::numeric_limits<double>::infinity();
        for (const AnalyticalHalfSpacePlane& plane : solidBlock.boundaryPlanes) {
            const double planeDistanceMeters = evaluatePlaneDistanceRaw(plane, queryPointMeters);
            if (planeDistanceMeters < -analyticalBoundaryEpsilonMeters) {
                blockNonSeamMaximumMeters = std::max(blockNonSeamMaximumMeters, planeDistanceMeters);
            }
        }
        if (std::isfinite(blockNonSeamMaximumMeters)) {
            conservativeDepthMeters = std::max(conservativeDepthMeters, blockNonSeamMaximumMeters);
        }
    }
    if (!stratifiedField.voidCavities.empty()) {
        double nearestVoidBoundaryMeters = std::numeric_limits<double>::infinity();
        for (const AnalyticalConvexSolid& voidCavity : stratifiedField.voidCavities) {
            nearestVoidBoundaryMeters =
                std::min(nearestVoidBoundaryMeters, evaluateConvexSolidDistanceRaw(voidCavity, queryPointMeters));
        }
        if (nearestVoidBoundaryMeters > analyticalBoundaryEpsilonMeters) {
            conservativeDepthMeters = std::max(conservativeDepthMeters, -nearestVoidBoundaryMeters);
        }
    }
    if (!std::isfinite(conservativeDepthMeters) || conservativeDepthMeters >= 0.0) {
        return fallbackNegativeDepthMeters;
    }
    return std::min(conservativeDepthMeters, fallbackNegativeDepthMeters);
}

} // namespace derivean::engine::analyticalContouring::detail
