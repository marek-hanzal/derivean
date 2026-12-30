#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "planet-surface/fn/PackSurfaceAlbedo.hpp"
#include "planet-surface/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalBandBProjection.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/ApplyFluidContactCapillaryBand.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <optional>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

inline constexpr std::uint32_t cdlodCoarseEvenSide = cdlodTileMacroCellsPerSide + 1U;
inline constexpr std::uint32_t cdlodCoarseHaloSide = cdlodCoarseEvenSide + 2U;

[[nodiscard]] inline bool isCdlodSculptedLandArchetype(
    engine::terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    using engine::terrainArchetypes::ArchetypeIdentifier;
    return identifier != ArchetypeIdentifier::Fallback && identifier != ArchetypeIdentifier::MoltenSilicateOcean &&
           identifier != ArchetypeIdentifier::LiquidWaterOcean;
}

inline void interpolateCdlodCoarseMorphTarget(std::uint32_t eastIndex, std::uint32_t southIndex,
                                              const std::vector<double>& coarseHaloElevations,
                                              const std::vector<glm::vec3>& coarseEvenNormals,
                                              double& coarseElevationOut, glm::vec3& coarseNormalOut) noexcept {
    const std::uint32_t evenEast = eastIndex / 2U;
    const std::uint32_t evenSouth = southIndex / 2U;
    const bool oddEast = (eastIndex & 1U) != 0U;
    const bool oddSouth = (southIndex & 1U) != 0U;
    const auto coarseElevationAt = [&](std::uint32_t eastSlot, std::uint32_t southSlot) noexcept {
        return coarseHaloElevations[static_cast<std::size_t>(southSlot + 1U) * cdlodCoarseHaloSide + (eastSlot + 1U)];
    };
    const auto coarseNormalAt = [&](std::uint32_t eastSlot, std::uint32_t southSlot) noexcept {
        return coarseEvenNormals[static_cast<std::size_t>(southSlot) * cdlodCoarseEvenSide + eastSlot];
    };
    if (!oddEast && !oddSouth) {
        coarseElevationOut = coarseElevationAt(evenEast, evenSouth);
        coarseNormalOut = coarseNormalAt(evenEast, evenSouth);
    } else if (oddEast && !oddSouth) {
        coarseElevationOut =
            0.5 * (coarseElevationAt(evenEast, evenSouth) + coarseElevationAt(evenEast + 1U, evenSouth));
        coarseNormalOut =
            glm::normalize(coarseNormalAt(evenEast, evenSouth) + coarseNormalAt(evenEast + 1U, evenSouth));
    } else if (!oddEast && oddSouth) {
        coarseElevationOut =
            0.5 * (coarseElevationAt(evenEast, evenSouth) + coarseElevationAt(evenEast, evenSouth + 1U));
        coarseNormalOut =
            glm::normalize(coarseNormalAt(evenEast, evenSouth) + coarseNormalAt(evenEast, evenSouth + 1U));
    } else if (((evenEast ^ evenSouth) & 1U) == 0U) {
        coarseElevationOut =
            0.5 * (coarseElevationAt(evenEast, evenSouth) + coarseElevationAt(evenEast + 1U, evenSouth + 1U));
        coarseNormalOut =
            glm::normalize(coarseNormalAt(evenEast, evenSouth) + coarseNormalAt(evenEast + 1U, evenSouth + 1U));
    } else {
        coarseElevationOut =
            0.5 * (coarseElevationAt(evenEast + 1U, evenSouth) + coarseElevationAt(evenEast, evenSouth + 1U));
        coarseNormalOut =
            glm::normalize(coarseNormalAt(evenEast + 1U, evenSouth) + coarseNormalAt(evenEast, evenSouth + 1U));
    }
}

[[nodiscard]] inline CdlodTerrainGpuVertex packCdlodHeightfieldVertex(
    double eastMeters, double southMeters, double fineElevation, double coarseElevation, const glm::vec3& fineNormal,
    const glm::vec3& coarseNormal, const engine::terrainArchetypes::WorldArchetypeContext& context,
    const engine::terrainArchetypes::RegionalArchetypeWeights& weights,
    const engine::terrainArchetypes::ArchetypeLodContext& lodContext, double planetRadiusMeters,
    double vertexSpacingMeters, const engine::terrainArchetypes::ArchetypeCachedPointSample* cachedPoint = nullptr,
    const engine::terrainArchetypes::PreparedBolideTileCraterList* preparedBolideCraters = nullptr,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr,
    const glm::vec4* precomputedOctahedralPair = nullptr) noexcept {
    using namespace engine::terrainArchetypes;
    static_cast<void>(lodContext);
    const ArchetypeIdentifier primary = weights.primaryIdentifier;
    const float primaryWeight = weights.weights[archetypeIdentifierIndex(primary)];

    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = fallbackSurfaceRoughness;
    float wetness = 0.0f;
    float snowIceCover = 0.0f;
    float temperatureKelvin = static_cast<float>(context.surfaceTemperatureKelvin);
    float stratigraphicBandPhase = 0.5f;
    float stratigraphicHeightOffsetMeters = 0.0f;
    std::uint8_t primaryMatterClass = engine::surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    std::uint8_t secondaryMatterClass = engine::surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    float secondaryMatterBlend = 0.0f;
    bool authoritativeMoltenPlate = false;
    const bool fullGeologicalStackOverride =
        cachedPoint != nullptr && cachedPoint->hasGeologicalFieldSample && cachedPoint->geologicalStackWeight >= 0.999f;

    if (!weights.isFallback && primary == ArchetypeIdentifier::MoltenSilicateOcean) {
        linearAlbedoRgb = chilledSilicateCrustAlbedoRgb;
        roughness = chilledSilicateCrustRoughness;
        authoritativeMoltenPlate = true;
        primaryMatterClass = engine::surfaceVolumetricTerrain::volumetricMatterMoltenSilicateCrust;
        secondaryMatterClass = engine::surfaceVolumetricTerrain::volumetricMatterMaficCrystalline;
    } else if (!fullGeologicalStackOverride && !weights.isFallback &&
               primary == ArchetypeIdentifier::LiquidWaterOcean && primaryWeight > 0.995f) {
        const glm::vec3 drySeabedAlbedoRgb = engine::terrainArchetypes::detail::evaluateDataDrivenLithologyAlbedoRgb(
            context.basaltFraction, context.felsicFraction, context.carbonateFraction,
            context.biogenicCarbonateFraction);
        ArchetypeVolumeSample volumeSample{
            .linearAlbedoRgb = engine::terrainArchetypes::detail::sanitizeLinearAlbedoRgb(
                engine::surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(drySeabedAlbedoRgb, 1.0)),
            .roughness = submergedSeabedRoughness,
            .temperatureKelvin = static_cast<float>(engine::terrainArchetypes::detail::sanitizeFiniteDouble(
                context.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin)),
            .wetnessFraction = 1.0f,
            .biogenicCarbonateFraction = static_cast<float>(
                engine::terrainArchetypes::detail::sanitizeClampedUnitDouble(context.biogenicCarbonateFraction)),
            .isFallbackGrey = false,
        };
        const bool hasOceanWater = engine::terrainArchetypes::detail::sanitizeNonNegativeDouble(
                                       context.waterDepthMeters) >= liquidWaterMinimumDepthMeters;
        applyLiveSurficialArchetypeModifiers(context, weights, ArchetypeFluidSample{.hasFluid = hasOceanWater},
                                             volumeSample);
        linearAlbedoRgb = volumeSample.linearAlbedoRgb;
        roughness = volumeSample.roughness;
        wetness = volumeSample.wetnessFraction;
        snowIceCover = volumeSample.snowIceCoverFraction;
        temperatureKelvin = volumeSample.temperatureKelvin;
        stratigraphicBandPhase = volumeSample.stratigraphicBandPhase;
    } else if (!fullGeologicalStackOverride && !weights.isFallback && isCdlodSculptedLandArchetype(primary) &&
               primaryWeight > 0.995f) {
        const core::Vector3Double worldPosition =
            core::scaleVector(context.unitDirection, planetRadiusMeters + fineElevation);
        const double upwardCosine = std::clamp(static_cast<double>(fineNormal.y), -1.0, 1.0);
        const ArchetypeThreeDimensionalDetailSample matter =
            (cachedPoint != nullptr && cachedPoint->valid)
                ? evaluateArchetypeThreeDimensionalSurfaceMatterFromCachedPoint(
                      worldPosition, fineElevation, fineElevation, context.unitDirection, upwardCosine, context,
                      weights, vertexSpacingMeters, *cachedPoint)
                : evaluateArchetypeThreeDimensionalSurfaceMatter(worldPosition, fineElevation, fineElevation,
                                                                 context.unitDirection, upwardCosine, context, weights,
                                                                 vertexSpacingMeters);
        ArchetypeVolumeSample volumeSample{
            .linearAlbedoRgb = matter.linearAlbedoRgb,
            .roughness = matter.roughness,
            .temperatureKelvin = static_cast<float>(
                std::max(context.surfaceTemperatureKelvin - 0.0065 * (fineElevation - context.elevationMeters), 50.0)),
            .wetnessFraction = matter.wetnessFraction,
            .primaryMatterClass = matter.primaryMatterClass,
            .secondaryMatterClass = matter.secondaryMatterClass,
            .secondaryMatterBlend = matter.secondaryMatterBlend,
            .stratigraphicBandPhase = matter.stratigraphicBandPhase,
            .snowIceCoverFraction = matter.snowIceCoverFraction,
            .isFallbackGrey = false,
        };
        applyLiveSurficialArchetypeModifiers(context, weights, ArchetypeFluidSample{.isFallback = false}, volumeSample);
        linearAlbedoRgb = volumeSample.linearAlbedoRgb;
        roughness = volumeSample.roughness;
        wetness = volumeSample.wetnessFraction;
        snowIceCover = volumeSample.snowIceCoverFraction;
        temperatureKelvin = volumeSample.temperatureKelvin;
        stratigraphicBandPhase = volumeSample.stratigraphicBandPhase;
        primaryMatterClass = volumeSample.primaryMatterClass;
        secondaryMatterClass = volumeSample.secondaryMatterClass;
        secondaryMatterBlend = volumeSample.secondaryMatterBlend;
    } else if (!fullGeologicalStackOverride && !weights.isFallback) {
        const core::Vector3Double worldPosition =
            core::scaleVector(context.unitDirection, planetRadiusMeters + fineElevation);
        const double upwardCosine = std::clamp(static_cast<double>(fineNormal.y), -1.0, 1.0);
        const ArchetypeVolumeSample blendedVolume = evaluateBlendedArchetypeSurfaceMatterFromHeightfield(
            worldPosition, fineElevation, upwardCosine, context, weights, vertexSpacingMeters, cachedPoint,
            preparedBolideCraters);
        linearAlbedoRgb = blendedVolume.linearAlbedoRgb;
        roughness = blendedVolume.roughness;
        wetness = blendedVolume.wetnessFraction;
        snowIceCover = blendedVolume.snowIceCoverFraction;
        temperatureKelvin = blendedVolume.temperatureKelvin;
        stratigraphicBandPhase = blendedVolume.stratigraphicBandPhase;
        primaryMatterClass = blendedVolume.primaryMatterClass;
        secondaryMatterClass = blendedVolume.secondaryMatterClass;
        secondaryMatterBlend = blendedVolume.secondaryMatterBlend;
    }

    if (!authoritativeMoltenPlate) {
        const core::Vector3Double worldPosition =
            core::scaleVector(context.unitDirection, planetRadiusMeters + fineElevation);
        const auto geologicalOverlay = engine::terrainArchetypes::detail::applyBandBGeologicalSurfaceMatterToVertex(
            worldPosition, fineElevation, fineNormal, context, weights, vertexSpacingMeters, cachedPoint,
            stratigraphyState, linearAlbedoRgb, roughness, wetness, snowIceCover, temperatureKelvin,
            stratigraphicBandPhase, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend);
        if (geologicalOverlay.active) {
            stratigraphicHeightOffsetMeters = geologicalOverlay.stratigraphicHeightOffsetMeters;
        }
    }

    const engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{
        .roughness = roughness,
        .wetness = wetness,
        .exposedBedrockStrata =
            primaryMatterClass <= engine::surfaceVolumetricTerrain::volumetricMatterEvaporiteSalt ? 1.0f : 0.0f,
        .snowIceCover = snowIceCover,
        .mineralGrainScale = 0.5f,
    };
    const float coastalWaterContactProximity =
        (context.hasWater || context.hasNearbyWaterSurface)
            ? computeWaterContactProximityChannel(static_cast<float>(fineElevation),
                                                  static_cast<float>(context.waterSurfaceReferenceElevationMeters),
                                                  temperatureKelvin, snowIceCover, authoritativeMoltenPlate)
            : 0.0f;
    const float packedMaterialWord =
        world::packVolumetricTerrainMaterialWord(1.0f, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend,
                                                 stratigraphicBandPhase, coastalWaterContactProximity);
    const float packedTemperatureWord = world::packSurfaceTemperatureAndAttributesToSafeFloat(
        temperatureKelvin, opticalProperties, authoritativeMoltenPlate);
    const float packedAlbedoWord = world::packSurfaceMatteAlbedoToSafeFloat(linearAlbedoRgb, 0.0f, snowIceCover);
    const glm::vec4 fineAndCoarseOctahedral = precomputedOctahedralPair != nullptr
                                                  ? *precomputedOctahedralPair
                                                  : glm::vec4{world::encodeOctahedralChartUnitNormal(fineNormal),
                                                              world::encodeOctahedralChartUnitNormal(coarseNormal)};

    return CdlodTerrainGpuVertex{
        .positionAndCoarseElevation = {static_cast<float>(eastMeters), static_cast<float>(fineElevation),
                                       static_cast<float>(southMeters), static_cast<float>(coarseElevation)},
        .fineAndCoarseOctahedralNormals = fineAndCoarseOctahedral,
        .packedMatterThermalAndAlbedo = {packedMaterialWord, packedTemperatureWord, packedAlbedoWord,
                                         stratigraphicHeightOffsetMeters},
    };
}

} // namespace derivean::render::terrainTileManager::detail
