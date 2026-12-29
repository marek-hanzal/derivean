#pragma once

#include "planet-surface/fn/PackSurfaceAlbedo.hpp"
#include "planet-surface/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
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
    double vertexSpacingMeters) noexcept {
    using namespace engine::terrainArchetypes;
    constexpr ArchetypeDebugSettings solidDebugSettings{.enableMicroLayer = false, .enableInstanceChannel = false};
    const ArchetypeIdentifier primary = weights.primaryIdentifier;
    const float primaryWeight = weights.weights[archetypeIdentifierIndex(primary)];

    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = fallbackSurfaceRoughness;
    float wetness = 0.0f;
    float snowIceCover = 0.0f;
    float temperatureKelvin = static_cast<float>(context.surfaceTemperatureKelvin);
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = engine::surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    std::uint8_t secondaryMatterClass = engine::surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    float secondaryMatterBlend = 0.0f;
    bool authoritativeMoltenPlate = false;

    if (!weights.isFallback && primary == ArchetypeIdentifier::MoltenSilicateOcean) {
        linearAlbedoRgb = chilledSilicateCrustAlbedoRgb;
        roughness = chilledSilicateCrustRoughness;
        authoritativeMoltenPlate = true;
        primaryMatterClass = engine::surfaceVolumetricTerrain::volumetricMatterMoltenSilicateCrust;
        secondaryMatterClass = engine::surfaceVolumetricTerrain::volumetricMatterMaficCrystalline;
    } else if (!weights.isFallback && isCdlodSculptedLandArchetype(primary) && primaryWeight > 0.995f) {
        const core::Vector3Double worldPosition =
            core::scaleVector(context.unitDirection, planetRadiusMeters + fineElevation);
        const ArchetypeThreeDimensionalDetailSample matter = evaluateArchetypeThreeDimensionalSurfaceMatter(
            worldPosition, fineElevation, fineElevation, context.unitDirection,
            std::clamp(static_cast<double>(fineNormal.y), -1.0, 1.0), context, weights, vertexSpacingMeters);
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
    } else if (!weights.isFallback) {
        const LocalFeatureArchetypeResult local = evaluateLocalFeatureArchetype(
            context.worldPositionMeters, context, weights, lodContext, solidDebugSettings);
        linearAlbedoRgb = local.volume.linearAlbedoRgb;
        roughness = local.volume.roughness;
        wetness = local.volume.wetnessFraction;
        snowIceCover = local.volume.snowIceCoverFraction;
        temperatureKelvin = local.volume.temperatureKelvin;
        stratigraphicBandPhase = local.volume.stratigraphicBandPhase;
        primaryMatterClass = local.volume.primaryMatterClass;
        secondaryMatterClass = local.volume.secondaryMatterClass;
        secondaryMatterBlend = local.volume.secondaryMatterBlend;
    }

    const engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{
        .roughness = roughness,
        .wetness = wetness,
        .exposedBedrockStrata =
            primaryMatterClass <= engine::surfaceVolumetricTerrain::volumetricMatterEvaporiteSalt ? 1.0f : 0.0f,
        .snowIceCover = snowIceCover,
        .mineralGrainScale = 0.5f,
    };
    const float packedMaterialWord = world::packVolumetricTerrainMaterialWord(
        1.0f, primaryMatterClass, secondaryMatterClass, secondaryMatterBlend, stratigraphicBandPhase, wetness);
    const float packedTemperatureWord = world::packSurfaceTemperatureAndAttributesToSafeFloat(
        temperatureKelvin, opticalProperties, authoritativeMoltenPlate);
    const float packedAlbedoWord = world::packSurfaceMatteAlbedoToSafeFloat(linearAlbedoRgb, 0.0f, snowIceCover);
    const glm::vec2 fineOctahedralNormal = world::encodeOctahedralChartUnitNormal(fineNormal);
    const glm::vec2 coarseOctahedralNormal = world::encodeOctahedralChartUnitNormal(coarseNormal);

    return CdlodTerrainGpuVertex{
        .positionAndCoarseElevation = {static_cast<float>(eastMeters), static_cast<float>(fineElevation),
                                       static_cast<float>(southMeters), static_cast<float>(coarseElevation)},
        .fineAndCoarseOctahedralNormals = {fineOctahedralNormal.x, fineOctahedralNormal.y, coarseOctahedralNormal.x,
                                           coarseOctahedralNormal.y},
        .packedMatterThermalAndAlbedo = {packedMaterialWord, packedTemperatureWord, packedAlbedoWord, 0.0f},
    };
}

} // namespace derivean::render::terrainTileManager::detail
