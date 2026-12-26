#pragma once

#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/fn/InternalSurfaceClutterPrimitives.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::surfaceClutter::detail {

struct ClusterStoneSpecification {
    glm::dvec3 horizontalOffsetMeters{0.0, 0.0, 0.0};
    double stoneScale = 0.30;
    double verticalRootRecess = 0.0;
    dualContouring::detail::UnitQuaternion orientation{};
    std::vector<ClutterCleavagePlane> planes;
};

struct ArchetypeShapeDescriptor {
    std::uint32_t familyIndex = 0U;
    std::uint32_t variantIndex = 0U;
    glm::dvec3 triaxialAspect{1.0, 0.65, 0.85};
    double creaseSplitAngleDegrees = 30.0;
    double fracturePhaseRadians = 0.0;
    double asymmetryTaperX = 0.0;
    double cobblePrimaryLobePhase = 0.0;
    double cobbleSecondaryLobePhase = 0.0;
    double slabStepAxisCosine = 1.0;
    double slabStepAxisSine = 0.0;
    double slabStepThreshold = 0.15;
    double slabStepDropFraction = 0.24;
    std::vector<ClutterCleavagePlane> cleavagePlanes;
    std::vector<ClusterStoneSpecification> clusterStones;
};

inline void populateStratifiedSlabPlanes(std::uint64_t& state, ArchetypeShapeDescriptor& descriptor) {
    using namespace dualContouring::detail;
    constexpr std::array<double, 4U> slabHeightRatios{0.28, 0.31, 0.34, 0.37};
    constexpr std::array<double, 4U> slabWidthRatios{0.72, 0.86, 0.67, 0.89};
    descriptor.triaxialAspect =
        glm::dvec3{1.0, slabHeightRatios[descriptor.variantIndex], slabWidthRatios[descriptor.variantIndex]};
    descriptor.creaseSplitAngleDegrees = 36.0;
    const double stepAzimuth = sampleUniformRange(state, 0.0, 2.0 * std::numbers::pi);
    descriptor.slabStepAxisCosine = std::cos(stepAzimuth);
    descriptor.slabStepAxisSine = std::sin(stepAzimuth);
    descriptor.slabStepThreshold = sampleUniformRange(state, 0.05, 0.28);
    descriptor.slabStepDropFraction = sampleUniformRange(state, 0.20, 0.30);

    const double topTiltX = sampleUniformRange(state, -0.07, 0.07);
    const double topTiltZ = sampleUniformRange(state, -0.07, 0.07);
    descriptor.cleavagePlanes.push_back(ClutterCleavagePlane{
        .unitNormal = glm::normalize(glm::dvec3{topTiltX, 1.0, topTiltZ}),
        .distanceOffset = descriptor.triaxialAspect.y,
    });
    descriptor.cleavagePlanes.push_back(ClutterCleavagePlane{
        .unitNormal = glm::normalize(glm::dvec3{-0.5 * topTiltX, -1.0, -0.5 * topTiltZ}),
        .distanceOffset = descriptor.triaxialAspect.y * 0.94,
    });
    const std::uint32_t perimeterJointCount = 6U + (descriptor.variantIndex % 3U);
    const double ringPhase = sampleUniformRange(state, 0.0, 2.0 * std::numbers::pi);
    for (std::uint32_t jointIndex = 0U; jointIndex < perimeterJointCount; ++jointIndex) {
        const double azimuth =
            ringPhase +
            (2.0 * std::numbers::pi * static_cast<double>(jointIndex)) / static_cast<double>(perimeterJointCount) +
            sampleUniformRange(state, -0.22, 0.22);
        const double verticalTilt = sampleUniformRange(state, -0.20, 0.24);
        const glm::dvec3 unitNormal = glm::normalize(glm::dvec3{std::cos(azimuth), verticalTilt, std::sin(azimuth)});
        const double horizontalExtent =
            std::hypot(unitNormal.x * descriptor.triaxialAspect.x, unitNormal.z * descriptor.triaxialAspect.z);
        descriptor.cleavagePlanes.push_back(ClutterCleavagePlane{
            .unitNormal = unitNormal,
            .distanceOffset = horizontalExtent * sampleUniformRange(state, 0.84, 1.04),
        });
    }
}

inline void populateMultiStoneClusterSpecifications(std::uint64_t& state, ArchetypeShapeDescriptor& descriptor) {
    using namespace dualContouring::detail;
    descriptor.creaseSplitAngleDegrees = 42.0;
    const std::uint32_t stoneCount = descriptor.variantIndex == 1U ? 4U : 5U;
    descriptor.clusterStones.reserve(stoneCount);
    const double baseAzimuth = sampleUniformRange(state, 0.0, 2.0 * std::numbers::pi);
    const double goldenStep = std::numbers::pi * (3.0 - std::sqrt(5.0));
    for (std::uint32_t stoneIndex = 0U; stoneIndex < stoneCount; ++stoneIndex) {
        const bool isHeroStone = (stoneIndex == 0U);
        const double radialDistance =
            isHeroStone ? sampleUniformRange(state, 0.05, 0.16) : sampleUniformRange(state, 0.44, 0.66);
        const double azimuth =
            baseAzimuth + goldenStep * static_cast<double>(stoneIndex) + sampleUniformRange(state, -0.28, 0.28);
        const double stoneScale =
            isHeroStone ? sampleUniformRange(state, 0.42, 0.49) : sampleUniformRange(state, 0.24, 0.34);
        const glm::dvec3 aspect{
            1.0,
            sampleUniformRange(state, 0.72, 0.90),
            sampleUniformRange(state, 0.70, 0.92),
        };
        const double halfYaw = 0.5 * sampleUniformRange(state, 0.0, 2.0 * std::numbers::pi);
        const double halfTilt = 0.5 * sampleUniformRange(state, -0.26, 0.26);
        const UnitQuaternion orientation{
            .scalarW = std::cos(halfYaw) * std::cos(halfTilt),
            .vectorX = std::cos(halfYaw) * std::sin(halfTilt),
            .vectorY = std::sin(halfYaw) * std::cos(halfTilt),
            .vectorZ = -std::sin(halfYaw) * std::sin(halfTilt),
        };
        descriptor.clusterStones.push_back(ClusterStoneSpecification{
            .horizontalOffsetMeters = {radialDistance * std::cos(azimuth), 0.0, radialDistance * std::sin(azimuth)},
            .stoneScale = stoneScale,
            .verticalRootRecess = isHeroStone ? 0.0 : sampleUniformRange(state, 0.01, 0.04),
            .orientation = orientation,
            .planes = buildAngularRockCleavagePlanes(state, 6U, aspect, 0.74),
        });
    }
}

[[nodiscard]] inline ArchetypeShapeDescriptor buildArchetypeShapeDescriptor(std::uint32_t archetypeIndex) {
    using namespace dualContouring::detail;
    ArchetypeShapeDescriptor descriptor{};
    descriptor.familyIndex = archetypeIndex / surfaceClutterVariantsPerFamily;
    descriptor.variantIndex = archetypeIndex % surfaceClutterVariantsPerFamily;
    std::uint64_t state =
        ((static_cast<std::uint64_t>(archetypeIndex) + 17ULL) * 0x9E3779B97F4A7C15ULL) ^ 0xBF58476D1CE4E5B9ULL;
    descriptor.fracturePhaseRadians = sampleUniformRange(state, 0.0, 2.0 * std::numbers::pi);

    if (descriptor.familyIndex == 0U) {
        // 0..3: Angular talus & frost-shattered cliff blocks (9..12 intersecting cleavage planes).
        descriptor.triaxialAspect = glm::dvec3{
            1.0,
            sampleUniformRange(state, 0.60, 0.82),
            sampleUniformRange(state, 0.70, 0.94),
        };
        descriptor.creaseSplitAngleDegrees = 38.0;
        descriptor.cleavagePlanes =
            buildAngularRockCleavagePlanes(state, 7U + descriptor.variantIndex, descriptor.triaxialAspect, 0.76);
    } else if (descriptor.familyIndex == 1U) {
        // 4..7: Water-worn river & coastal cobbles (triaxial flattened ellipsoids with tumbled wear).
        constexpr std::array<double, 4U> cobbleHeightRatios{0.46, 0.51, 0.55, 0.59};
        constexpr std::array<double, 4U> cobbleWidthRatios{0.84, 0.74, 0.88, 0.78};
        descriptor.triaxialAspect =
            glm::dvec3{1.0, cobbleHeightRatios[descriptor.variantIndex], cobbleWidthRatios[descriptor.variantIndex]};
        descriptor.creaseSplitAngleDegrees = 60.0;
        descriptor.asymmetryTaperX = sampleUniformRange(state, -0.12, 0.12);
        descriptor.cobblePrimaryLobePhase = sampleUniformRange(state, 0.0, 2.0 * std::numbers::pi);
        descriptor.cobbleSecondaryLobePhase = sampleUniformRange(state, 0.0, 2.0 * std::numbers::pi);
    } else if (descriptor.familyIndex == 2U) {
        populateStratifiedSlabPlanes(state, descriptor);
    } else {
        populateMultiStoneClusterSpecifications(state, descriptor);
    }
    return descriptor;
}

[[nodiscard]] inline glm::dvec3 evaluateSingleRockSurfacePoint(const ArchetypeShapeDescriptor& descriptor,
                                                               const glm::dvec3& unitDirection) noexcept {
    if (descriptor.familyIndex == 1U) {
        const double azimuth = std::atan2(unitDirection.z, unitDirection.x);
        const double equatorialBand = std::max(0.0, 1.0 - unitDirection.y * unitDirection.y);
        const double wearModulation =
            1.0 + 0.044 * std::sin(2.0 * azimuth + descriptor.cobblePrimaryLobePhase) * equatorialBand +
            0.028 * std::cos(3.0 * azimuth + descriptor.cobbleSecondaryLobePhase) * equatorialBand +
            0.016 * std::sin(4.5 * unitDirection.x - 3.8 * unitDirection.z + descriptor.fracturePhaseRadians) *
                std::cos(3.9 * unitDirection.y + descriptor.cobblePrimaryLobePhase);
        glm::dvec3 point{
            unitDirection.x * descriptor.triaxialAspect.x * wearModulation,
            unitDirection.y * descriptor.triaxialAspect.y * wearModulation,
            unitDirection.z * descriptor.triaxialAspect.z * wearModulation,
        };
        point.y *= (1.0 + descriptor.asymmetryTaperX * unitDirection.x);
        point.z *= (1.0 + 0.65 * descriptor.asymmetryTaperX * unitDirection.x);
        if (unitDirection.y < -0.25) {
            const double undersideBlend = std::clamp((-unitDirection.y - 0.25) / 0.70, 0.0, 1.0);
            point.y = glm::mix(point.y, -0.76 * descriptor.triaxialAspect.y, undersideBlend * 0.38);
        }
        return point;
    }

    const double baseDistance = intersectCleavagePlanesAlongDirection(descriptor.cleavagePlanes, unitDirection);
    const double phase = descriptor.fracturePhaseRadians;
    // Two-octave triaxial micro-displacement sculpts chiseled surface relief along cleavage facets.
    const double broadFacetWave = std::sin(3.4 * unitDirection.x + 2.1 * unitDirection.y + phase) *
                                  std::cos(3.1 * unitDirection.z - 1.9 * unitDirection.y - 0.7 * phase);
    const double fineChiselWave =
        std::sin(6.7 * unitDirection.x - 5.3 * unitDirection.z + 4.1 * unitDirection.y + 1.3 * phase) *
        std::cos(5.9 * unitDirection.z + 4.7 * unitDirection.x - 3.7 * unitDirection.y - 0.9 * phase);
    const double microReliefScale =
        1.0 + (descriptor.familyIndex == 2U ? 0.024 : 0.036) * broadFacetWave + 0.018 * fineChiselWave;
    glm::dvec3 point = unitDirection * (baseDistance * microReliefScale);
    if (descriptor.familyIndex == 2U && point.y > 0.12 * descriptor.triaxialAspect.y) {
        const double projectedAlongStep =
            point.x * descriptor.slabStepAxisCosine + point.z * descriptor.slabStepAxisSine;
        const double stepRamp = std::clamp((projectedAlongStep - descriptor.slabStepThreshold) / 0.14, 0.0, 1.0);
        point.y -= descriptor.triaxialAspect.y * descriptor.slabStepDropFraction * stepRamp;
    }
    return point;
}

} // namespace derivean::engine::surfaceClutter::detail
