#pragma once

#include "dual-contouring/fn/InternalRockCleavagePlanes.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-clutter/fn/InternalSurfaceClutterPlacement.hpp"
#include "surface-clutter/schema/SurfaceClutterArchetypeAtlas.hpp"
#include "surface-clutter/schema/SurfaceClutterInstance.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::surfaceClutter::detail {

[[nodiscard]] inline std::uint8_t mapLithologyFamilyToDetailLayerIndex(std::uint8_t lithologyFamily) noexcept {
    using namespace surfaceExplorer;
    switch (lithologyFamily) {
    case surfaceLithologyFamilySandstoneSedimentary:
    case surfaceLithologyFamilyShaleFine:
        return 1U;
    case surfaceLithologyFamilyBasaltMafic:
        return 2U;
    case surfaceLithologyFamilyLimestoneCarbonate:
    case surfaceLithologyFamilyEvaporite:
        return 3U;
    case surfaceLithologyFamilyGraniteFelsic:
    default:
        return 0U;
    }
}

[[nodiscard]] inline glm::quat buildRotationFromUpToNormal(const glm::vec3& unitNormal) noexcept {
    const glm::vec3 worldUp{0.0f, 1.0f, 0.0f};
    const float cosine = std::clamp(glm::dot(worldUp, unitNormal), -1.0f, 1.0f);
    if (cosine > 0.99999f) {
        return glm::quat{1.0f, 0.0f, 0.0f, 0.0f};
    }
    if (cosine < -0.99999f) {
        return glm::quat{0.0f, 1.0f, 0.0f, 0.0f};
    }
    const glm::vec3 crossAxis = glm::cross(worldUp, unitNormal);
    const float axisLength = glm::length(crossAxis);
    if (axisLength <= 1.0e-6f) {
        return cosine < 0.0f ? glm::quat{0.0f, 1.0f, 0.0f, 0.0f} : glm::quat{1.0f, 0.0f, 0.0f, 0.0f};
    }
    return glm::angleAxis(std::acos(cosine), crossAxis / axisLength);
}

[[nodiscard]] inline SurfaceClutterInstance assembleGroundedSurfaceClutterInstance(
    const SurfaceClutterArchetypeLevelSlice& slice, const ClutterPlacementDecision& decision,
    const surfaceExplorer::SurfaceMaterialSample& materialSample, glm::dvec2 chartPointMeters,
    double groundElevationMeters, const glm::dvec3& surfaceNormal, double effectiveSlopeGradient,
    std::uint64_t& generatorState) noexcept {
    using namespace dualContouring::detail;

    const glm::quat normalAlignment =
        glm::slerp(glm::quat{1.0f, 0.0f, 0.0f, 0.0f}, buildRotationFromUpToNormal(glm::vec3(surfaceNormal)), 0.72f);
    const float yawRadians = static_cast<float>(sampleUniformRange(generatorState, 0.0, 2.0 * std::numbers::pi));
    const float tiltRadians = static_cast<float>(
        sampleUniformRange(generatorState, -decision.maximumTiltRadians, decision.maximumTiltRadians));
    const float tiltAzimuth = static_cast<float>(sampleUniformRange(generatorState, 0.0, 2.0 * std::numbers::pi));
    const glm::quat orientationChart =
        glm::normalize(normalAlignment * glm::angleAxis(yawRadians, glm::vec3{0.0f, 1.0f, 0.0f}) *
                       glm::angleAxis(tiltRadians, glm::vec3{std::cos(tiltAzimuth), 0.0f, std::sin(tiltAzimuth)}));

    const double halfHeightMeters = static_cast<double>(slice.localHalfExtentsUnit.y) * decision.uniformScaleMeters;
    const double horizontalExtentMeters = std::hypot(static_cast<double>(slice.localHalfExtentsUnit.x),
                                                     static_cast<double>(slice.localHalfExtentsUnit.z)) *
                                          decision.uniformScaleMeters;
    const double minimumVerticalBurialMeters = (0.18 * decision.uniformScaleMeters) / std::max(surfaceNormal.y, 0.70);
    const double targetBurialMeters =
        decision.burialFraction * 2.0 * halfHeightMeters + 0.12 * effectiveSlopeGradient * horizontalExtentMeters;
    const double minimumBurialMeters = 0.18 * decision.uniformScaleMeters;
    const double maximumBurialMeters = std::max(minimumBurialMeters, 0.84 * halfHeightMeters);
    const double burialDepthMeters =
        std::clamp(std::max(targetBurialMeters, minimumVerticalBurialMeters), minimumBurialMeters, maximumBurialMeters);
    const glm::dvec3 chartPositionMeters = glm::dvec3{chartPointMeters.x, groundElevationMeters, chartPointMeters.y} +
                                           surfaceNormal * (halfHeightMeters - burialDepthMeters);

    const glm::vec3 baseSubstrate = glm::dot(materialSample.layerStack.mineralSubstrateAlbedoRgb,
                                             materialSample.layerStack.mineralSubstrateAlbedoRgb) > 1.0e-5f
                                        ? materialSample.layerStack.mineralSubstrateAlbedoRgb
                                        : materialSample.matteAlbedoRgb;
    const float luminanceScale = static_cast<float>(sampleUniformRange(generatorState, 0.82, 1.16));
    const float warmCoolShift = static_cast<float>(sampleUniformRange(generatorState, -0.05, 0.05));
    const glm::vec3 weatheringTint =
        luminanceScale * glm::vec3{1.0f + warmCoolShift, 1.0f + 0.25f * warmCoolShift, 1.0f - warmCoolShift};
    const glm::vec3 mineralAlbedoRgb = glm::clamp(baseSubstrate * weatheringTint, glm::vec3{0.02f}, glm::vec3{0.92f});

    const float wetnessFraction = materialSample.oceanSurfaceDecomposition.hasWater
                                      ? 1.0f
                                      : std::clamp(std::max(materialSample.opticalProperties.wetness,
                                                            static_cast<float>(0.65 * decision.waterlineWeight)),
                                                   0.0f, 1.0f);
    const double snowSlopeFade = 1.0 - 0.35 * simulation::math::evaluateSmoothStep(0.45, 0.90, effectiveSlopeGradient);
    const float snowCoverFraction = std::clamp(
        std::max(materialSample.layerStack.snowBlanketFraction, materialSample.opticalProperties.snowIceCover) *
            static_cast<float>(snowSlopeFade),
        0.0f, 1.0f);
    const bool useMossCollar = materialSample.layerStack.vegetationCoverFraction > 0.35f ||
                               (materialSample.layerStack.vegetationCoverFraction > 0.20f && wetnessFraction > 0.15f);
    const float dustOrMossCollarFraction =
        useMossCollar
            ? std::clamp(0.35f + 0.65f * materialSample.layerStack.vegetationCoverFraction, 0.0f, 1.0f)
            : static_cast<float>(std::clamp(
                  std::max({static_cast<double>(materialSample.layerStack.soilCoverFraction), decision.deflationLag,
                            0.45 * static_cast<double>(materialSample.layerStack.talusScreeCoverFraction)}),
                  0.15, 0.90));

    return SurfaceClutterInstance{
        .chartPositionMeters = chartPositionMeters,
        .orientationChart = orientationChart,
        .mineralAlbedoRgb = mineralAlbedoRgb,
        .uniformScaleMeters = static_cast<float>(decision.uniformScaleMeters),
        .snowCoverFraction = snowCoverFraction,
        .wetnessFraction = wetnessFraction,
        .dustOrMossCollarFraction = dustOrMossCollarFraction,
        .surfaceTemperatureKelvin = materialSample.surfaceTemperatureKelvin,
        .archetypeIndex = decision.archetypeIndex,
        .detailLayerIndex = mapLithologyFamilyToDetailLayerIndex(materialSample.layerStack.lithologyFamily),
        .collarMaterialMode = static_cast<std::uint8_t>(useMossCollar ? 1U : 0U),
    };
}

} // namespace derivean::engine::surfaceClutter::detail
