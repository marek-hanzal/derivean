#pragma once

#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <array>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline regionalCrustCascade::RegionalCrustSourceView makeRegionalCrustSourceView(
    const PlanetarySurfaceRelief& relief) noexcept {
    return regionalCrustCascade::RegionalCrustSourceView{
        .surfaceGrid = relief.grid.get(),
        .crustalSurface = relief.crustalSurface.get(),
        .impactCatalog = relief.impactCatalog.get(),
        .impactSpatialIndex = relief.impactSpatialIndex.get(),
        .cellElevationsMeters = relief.cellElevationsMeters,
        .cellHorizonElevationsMeters = relief.cellHorizonElevationsMeters,
        .cellPlasticDamages = relief.cellPlasticDamages,
        .cellSlopeMagnitudes = relief.cellSlopeMagnitudes,
        .cellSurfaceTemperaturesKelvin = relief.cellSurfaceTemperaturesKelvin,
        .cellStratigraphy = relief.cellStratigraphy,
        .planetRadiusMeters = relief.referenceRadiusMeters,
        .characteristicCellSpacingMeters = relief.characteristicCellSpacingMeters,
        .sourceRunIdentity = relief.sourceRunIdentity,
        .sourceMatterRevision = relief.sourceMatterRevision,
        .sourceCrustalSurfaceRevision = relief.sourceCrustalSurfaceRevision,
        .hasPlasticDamage = relief.hasPlasticDamage,
        .hasStratigraphy = relief.hasStratigraphy,
        .usesCrustalSurfaceGrid = relief.usesCrustalSurfaceGrid,
    };
}

// Dispatches one planetary point query cleanly through the two-stage regional cascade (with smooth 10% cross-fade to
// L_surface + macro craters beyond 58-64 km) or falls back directly to L_surface when cascade is inactive.
[[nodiscard]] inline UnifiedCrustalPointEvaluation evaluatePlanetarySurfacePointWithCascade(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& vertexDamages,
    const std::array<double, 3U>& vertexHorizons, const std::array<double, 3U>& vertexSlopes,
    const std::array<CellStratigraphySummary, 3U>& vertexStratigraphy, const std::array<double, 3U>& barycentricWeights,
    float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions) noexcept {
    if (relief.usesCrustalSurfaceGrid && !relief.isUniformElevation && relief.regionalCascadeCache != nullptr) {
        const regionalCrustCascade::RegionalCascadeSamplingOptions resolvedOptions =
            cascadeOptions != nullptr ? *cascadeOptions : regionalCrustCascade::RegionalCascadeSamplingOptions{};
        double cascadeWeight = 0.0;
        const auto sourceView = makeRegionalCrustSourceView(relief);
        const auto cascadeSample = regionalCrustCascade::sampleRegionalCascadeBlended(
            *relief.regionalCascadeCache, sourceView, direction, resolvedOptions, cascadeWeight);
        if (cascadeSample.valid && cascadeWeight > 0.0) {
            const double linearBaseElevation = barycentricWeights[0] * vertexElevations[0] +
                                               barycentricWeights[1] * vertexElevations[1] +
                                               barycentricWeights[2] * vertexElevations[2];
            auto evaluated = evaluateUnifiedCrustalSurfacePointFromCascade(
                cascadeSample, linearBaseElevation, vertexHorizons, vertexStratigraphy, barycentricWeights,
                relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo);
            if (cascadeWeight < 1.0) {
                const auto farEvaluated = evaluateUnifiedCrustalSurfacePoint(
                    *relief.grid, direction, nearestCellIndex, vertexElevations, vertexDamages, vertexHorizons,
                    vertexSlopes, vertexStratigraphy, barycentricWeights, relief.characteristicCellSpacingMeters,
                    relief.hasPlasticDamage, relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo,
                    relief.impactCatalog.get(), relief.impactSpatialIndex.get(), true);
                const float blendFloat = static_cast<float>(cascadeWeight);
                evaluated.elevationMeters = farEvaluated.elevationMeters +
                                            cascadeWeight * (evaluated.elevationMeters - farEvaluated.elevationMeters);
                evaluated.effectiveTemperatureKelvin =
                    glm::mix(farEvaluated.effectiveTemperatureKelvin, evaluated.effectiveTemperatureKelvin, blendFloat);
                evaluated.matteAlbedoRgb = glm::mix(farEvaluated.matteAlbedoRgb, evaluated.matteAlbedoRgb, blendFloat);
            }
            return evaluated;
        }
        return evaluateUnifiedCrustalSurfacePoint(
            *relief.grid, direction, nearestCellIndex, vertexElevations, vertexDamages, vertexHorizons, vertexSlopes,
            vertexStratigraphy, barycentricWeights, relief.characteristicCellSpacingMeters, relief.hasPlasticDamage,
            relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo, relief.impactCatalog.get(),
            relief.impactSpatialIndex.get(), !resolvedOptions.forceAuthoritativeStageB);
    }
    return evaluateUnifiedCrustalSurfacePoint(
        *relief.grid, direction, nearestCellIndex, vertexElevations, vertexDamages, vertexHorizons, vertexSlopes,
        vertexStratigraphy, barycentricWeights, relief.characteristicCellSpacingMeters, relief.hasPlasticDamage,
        relief.hasStratigraphy, surfaceTemperatureKelvin, fallbackAlbedo, relief.impactCatalog.get(),
        relief.impactSpatialIndex.get());
}

} // namespace derivean::engine::surfaceExplorer
