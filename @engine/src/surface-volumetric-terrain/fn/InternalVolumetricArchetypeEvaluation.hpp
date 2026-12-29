#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Evaluates Layer 1 (Regional) + Layer 2 (VolumeChannel) of the terrain-archetypes hierarchy directly from a raw SCVT
// WorldArchetypeContext without allocating micro-clutter vectors or routing through legacy SurfaceMaterialSample stacks.
inline void applyAuthoritativeArchetypeToVolumetricColumn(
    const terrainArchetypes::WorldArchetypeContext& archetypeContext, double sculptingLevelOfDetailWeight,
    VolumetricTerrainColumnContext& contextInOut) noexcept {
    constexpr terrainArchetypes::ArchetypeDebugSettings volumeOnlyDebugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    // Nyquist-attenuate Band A geometric crust-slab vertical relief cleanly across voxelFilterWidthMeters [1.25..6.0 m]
    // so foreground bricks (LOD 0..3) carve full 1.7..2.0 m 3D slabs while distant bricks meet Band B smoothly at 1 km.
    const double nyquistReliefWeight =
        1.0 - terrainArchetypes::detail::evaluateHermiteSmoothStep(1.25, 6.0, contextInOut.voxelFilterWidthMeters);
    const terrainArchetypes::ArchetypeDetailBudget bandADetailBudget{
        .detailBudget = std::clamp(sculptingLevelOfDetailWeight * nyquistReliefWeight, 0.0, 1.0),
        .distanceMeters = 0.0,
        .bandIndex = 0U,
    };
    const terrainArchetypes::RegionalArchetypeWeights regionalWeights =
        terrainArchetypes::evaluateRegionalArchetype(archetypeContext, volumeOnlyDebugSettings);
    const terrainArchetypes::LocalFeatureArchetypeResult localFeature = terrainArchetypes::evaluateLocalFeatureArchetype(
        archetypeContext.worldPositionMeters, archetypeContext, regionalWeights, bandADetailBudget,
        volumeOnlyDebugSettings);

    contextInOut.primaryArchetype = regionalWeights.primaryIdentifier;
    contextInOut.isArchetypeFallbackGrey =
        regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::Fallback;
    if (contextInOut.isArchetypeFallbackGrey) {
        contextInOut.archetypeLinearAlbedoRgb = terrainArchetypes::fallbackLinearAlbedoRgb;
        contextInOut.archetypeRoughness = terrainArchetypes::fallbackSurfaceRoughness;
        contextInOut.archetypeTemperatureKelvin = contextInOut.surfaceTemperatureKelvin;
        contextInOut.archetypeMoltenCrustWeight = 0.0f;
        contextInOut.archetypeWetnessFraction = 0.0f;
        contextInOut.solidBedElevationMeters = archetypeContext.solidSeabedElevationMeters;
        contextInOut.matteAlbedoRgb = terrainArchetypes::fallbackLinearAlbedoRgb;
        contextInOut.opticalProperties.roughness = terrainArchetypes::fallbackSurfaceRoughness;
        contextInOut.opticalProperties.wetness = 0.0f;
        contextInOut.opticalProperties.snowIceCover = 0.0f;
        return;
    }

    if (contextInOut.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean) {
        // Pack unaliased authoritative bulk magma temperature into archetypeTemperatureKelvin so Band A, Band B, and
        // Band C fragment shaders evaluate UnifiedArchetypeMagmaShading with identical thermal inputs.
        const float bulkTemperatureKelvin =
            localFeature.fluid.hasFluid ? localFeature.fluid.fluidTemperatureKelvin
                                        : static_cast<float>(archetypeContext.surfaceTemperatureKelvin);
        contextInOut.archetypeLinearAlbedoRgb = localFeature.volume.linearAlbedoRgb;
        contextInOut.archetypeRoughness = localFeature.volume.roughness;
        contextInOut.archetypeTemperatureKelvin = bulkTemperatureKelvin;
        contextInOut.archetypeMoltenCrustWeight = localFeature.volume.moltenCrustWeight;
        contextInOut.archetypeWetnessFraction = 0.0f;
        contextInOut.hasAuthoritativeMoltenSurface = true;
        contextInOut.moltenSuppressionWeight = 0.0;
        contextInOut.solidBedElevationMeters =
            archetypeContext.solidSeabedElevationMeters - localFeature.volume.signedDistanceMeters;
        contextInOut.matteAlbedoRgb = localFeature.volume.linearAlbedoRgb;
        contextInOut.surfaceTemperatureKelvin = localFeature.volume.temperatureKelvin;
        contextInOut.opticalProperties.roughness = localFeature.volume.roughness;
        contextInOut.opticalProperties.wetness = 0.0f;
        return;
    }

    // LiquidWaterOcean: VolumeChannel emits the solid seabed so TileFluidRenderer renders liquid ocean above; keep
    // consolidated sea-ice freeboard intact for polar live-overlay parity.
    contextInOut.archetypeLinearAlbedoRgb = localFeature.volume.linearAlbedoRgb;
    contextInOut.archetypeRoughness = localFeature.volume.roughness;
    contextInOut.archetypeTemperatureKelvin = localFeature.volume.temperatureKelvin;
    contextInOut.archetypeMoltenCrustWeight = 0.0f;
    contextInOut.archetypeWetnessFraction = localFeature.volume.wetnessFraction;
    if (archetypeContext.hasWater && !contextInOut.consolidatedSeaIce) {
        contextInOut.solidBedElevationMeters = clampVolumetricSubmergedBedElevationMeters(
            archetypeContext.solidSeabedElevationMeters, archetypeContext.waterSurfaceReferenceElevationMeters);
        contextInOut.matteAlbedoRgb = localFeature.volume.linearAlbedoRgb;
        contextInOut.opticalProperties.roughness = localFeature.volume.roughness;
        contextInOut.opticalProperties.wetness = localFeature.volume.wetnessFraction;
        contextInOut.opticalProperties.snowIceCover = 0.0f;
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
