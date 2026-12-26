#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/EvaluateImpactCraterOpticalOverlay.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/schema/ImpactCraterOpticalState.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceMaterialLayerStack.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline SurfaceMaterialLayerStack applySolidifiedBasaltOverlayToSurfaceMaterialLayerStack(
    SurfaceMaterialLayerStack stack, std::span<const float> cellSolidifiedBasaltCrustWeight,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    const glm::vec3& preBasaltAlbedoRgb, const glm::vec3& postBasaltAlbedoRgb) noexcept {
    const std::size_t cellCount = cellSolidifiedBasaltCrustWeight.size();
    if (vertexCellIndices[0U] >= cellCount || vertexCellIndices[1U] >= cellCount ||
        vertexCellIndices[2U] >= cellCount) {
        return stack;
    }
    const double weight =
        barycentricWeights[0U] * static_cast<double>(cellSolidifiedBasaltCrustWeight[vertexCellIndices[0U]]) +
        barycentricWeights[1U] * static_cast<double>(cellSolidifiedBasaltCrustWeight[vertexCellIndices[1U]]) +
        barycentricWeights[2U] * static_cast<double>(cellSolidifiedBasaltCrustWeight[vertexCellIndices[2U]]);
    if (!(weight > 1.0e-4)) {
        return stack;
    }
    if (const float preSquaredNorm = glm::dot(preBasaltAlbedoRgb, preBasaltAlbedoRgb); preSquaredNorm > 1.0e-6f) {
        const float basaltScale =
            std::clamp(glm::dot(postBasaltAlbedoRgb, preBasaltAlbedoRgb) / preSquaredNorm, 0.42f, 1.22f);
        stack.mineralSubstrateAlbedoRgb =
            glm::clamp(stack.mineralSubstrateAlbedoRgb * basaltScale, glm::vec3{0.015f}, glm::vec3{0.95f});
    }
    if (weight >= 0.5) {
        stack.lithologyFamily = surfaceLithologyFamilyBasaltMafic;
    }
    return sanitizeSurfaceMaterialLayerStack(stack);
}

[[nodiscard]] inline SurfaceMaterialLayerStack applyImpactCraterOverlayToSurfaceMaterialLayerStack(
    SurfaceMaterialLayerStack stack, const ImpactCraterOpticalState& craterOptical) noexcept {
    if (!craterOptical.active) {
        return stack;
    }
    applyImpactCraterOpticalOverlay(craterOptical.excavationDepthMeters, craterOptical.wallTalusFraction,
                                    craterOptical.ejectaThicknessMeters, craterOptical.ejectaRayIntensity,
                                    craterOptical.brecciaDamageBoost, craterOptical.boulderCoverage,
                                    craterOptical.regolithRoughnessVariation, stack.mineralSubstrateAlbedoRgb);
    const double excavationMask = craterOptical.excavationDepthMeters > 0.0
                                      ? -std::expm1(-std::min(craterOptical.excavationDepthMeters / 6.0, 20.0))
                                      : 0.0;
    const double ejectaMask = craterOptical.ejectaThicknessMeters > 0.0
                                  ? -std::expm1(-std::min(craterOptical.ejectaThicknessMeters / 2.5, 20.0))
                                  : 0.0;
    const float disturbance = clampLayerUnitFraction(static_cast<float>(std::max(
        {excavationMask, ejectaMask, craterOptical.wallTalusFraction, 0.75 * craterOptical.brecciaDamageBoost})));
    stack.soilCoverFraction *= (1.0f - disturbance);
    stack.vegetationCoverFraction *= (1.0f - disturbance);
    stack.talusScreeCoverFraction =
        std::max(stack.talusScreeCoverFraction,
                 clampLayerUnitFraction(
                     static_cast<float>(craterOptical.wallTalusFraction + 0.50 * craterOptical.boulderCoverage)));
    return sanitizeSurfaceMaterialLayerStack(stack);
}

[[nodiscard]] inline SurfaceMaterialLayerStack applyOceanAndSeaIceOverlayToSurfaceMaterialLayerStack(
    SurfaceMaterialLayerStack stack, const OceanAndSeaIceSurfaceDecomposition& ocean,
    const SurfaceOpticalProperties& opticalProperties) noexcept {
    if (!ocean.hasWater) {
        return stack;
    }
    stack.soilCoverFraction = 0.0f;
    stack.vegetationCoverFraction = 0.0f;
    stack.soilRegime = surfaceSoilRegimeNone;
    stack.vegetationRegime = surfaceVegetationRegimeNone;
    stack.snowBlanketFraction =
        ocean.seaIceBlendWeight > 0.0f
            ? clampLayerUnitFraction(std::max(opticalProperties.snowIceCover, ocean.seaIceBlendWeight))
            : 0.0f;
    stack.glacialBlueIceFraction =
        ocean.seaIceBlendWeight > 0.0f ? clampLayerUnitFraction(0.35f * ocean.seaIceBlendWeight) : 0.0f;
    return sanitizeSurfaceMaterialLayerStack(stack);
}

[[nodiscard]] inline SurfaceMaterialLayerStack finalizePlanetaryOverlaySurfaceMaterialLayerStack(
    SurfaceMaterialLayerStack stack, bool appliedCratersDuringProbe, const ImpactCraterOpticalState& craterOptical,
    const OceanAndSeaIceSurfaceDecomposition& ocean, const SurfaceOpticalProperties& opticalProperties) noexcept {
    if (!appliedCratersDuringProbe && craterOptical.active) {
        stack = applyImpactCraterOverlayToSurfaceMaterialLayerStack(stack, craterOptical);
    }
    if (ocean.hasWater) {
        stack = applyOceanAndSeaIceOverlayToSurfaceMaterialLayerStack(stack, ocean, opticalProperties);
    }
    return sanitizeSurfaceMaterialLayerStack(stack);
}

} // namespace derivean::engine::surfaceExplorer
