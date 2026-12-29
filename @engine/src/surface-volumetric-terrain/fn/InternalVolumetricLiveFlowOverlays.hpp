#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveEditFinalizer.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline bool applyNonWaterLocalFlowToVolumetricColumn(const surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                                     glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
                                                     VolumetricTerrainColumnContext& contextInOut) noexcept {
    const double sampledMagmaThicknessMeters =
        surfaceExplorer::sampleLocalSurfaceFlowMagmaThicknessMeters(localFlow, surfaceDirectionUnit);
    const bool columnHasPresentMagma =
        sampledMagmaThicknessMeters > surfaceExplorer::localSurfaceFlowMagmaPresenceThresholdMeters ||
        (!contextInOut.hasWater && contextInOut.hasAuthoritativeMoltenSurface);
    if (!columnHasPresentMagma) {
        return false;
    }

    const bool hadWaterSurface = contextInOut.hasWater && std::isfinite(contextInOut.waterSurfaceElevationMeters);
    const double preservedWaterSurfaceMeters = contextInOut.waterSurfaceElevationMeters;
    const double preservedStillWaterReferenceMeters =
        (hadWaterSurface && std::isfinite(contextInOut.stillWaterReferenceElevationMeters) &&
         contextInOut.stillWaterReferenceElevationMeters > -5.0e5)
            ? contextInOut.stillWaterReferenceElevationMeters
            : preservedWaterSurfaceMeters;
    const double preOverlayTrueBedMeters =
        hadWaterSurface ? (preservedWaterSurfaceMeters - std::max(0.0, contextInOut.waterDepthMeters))
                        : contextInOut.solidBedElevationMeters;
    const bool hasSculptedMoltenSlabRelief =
        !hadWaterSurface && !contextInOut.isArchetypeFallbackGrey &&
        contextInOut.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean;
    const double archetypeBaseBedMeters = contextInOut.archetypeWorldContext.solidSeabedElevationMeters;
    const double preservedMoltenSlabReliefOffsetMeters =
        hasSculptedMoltenSlabRelief ? (contextInOut.solidBedElevationMeters - archetypeBaseBedMeters) : 0.0;
    surfaceExplorer::SurfaceMaterialSample sample{
        .surfaceTemperatureKelvin = hasSculptedMoltenSlabRelief ? contextInOut.archetypeTemperatureKelvin
                                                                : contextInOut.surfaceTemperatureKelvin,
        .matteAlbedoRgb = contextInOut.matteAlbedoRgb,
        .opticalProperties = contextInOut.opticalProperties,
        .layerStack = contextInOut.layerStack,
    };
    if (hadWaterSurface) {
        sample.oceanSurfaceDecomposition = surfaceExplorer::OceanAndSeaIceSurfaceDecomposition{
            .solidBedElevationMeters = preOverlayTrueBedMeters,
            .effectiveWaterDepthMeters = contextInOut.waterDepthMeters,
            .planetaryWaterDepthMeters = contextInOut.waterDepthMeters,
            .waterSurfaceReferenceElevationMeters = preservedStillWaterReferenceMeters,
            .liquidWaveDisplacementMeters = preservedWaterSurfaceMeters - preservedStillWaterReferenceMeters,
            .seaIceBlendWeight = contextInOut.consolidatedSeaIce ? contextInOut.seaIceBlendWeight : 0.0f,
            .seabedWetnessFraction = contextInOut.seabedWetnessFraction,
            .dryBedAlbedoRgb = contextInOut.dryBedAlbedoRgb,
            .hasWater = true,
            .hasNearbyWaterSurface = true,
        };
    }

    double elevationMeters =
        hadWaterSurface ? preservedWaterSurfaceMeters
                        : (hasSculptedMoltenSlabRelief ? archetypeBaseBedMeters : contextInOut.solidBedElevationMeters);
    float moltenPlateWeight = 0.0f;
    float moltenBulkTemperatureKelvin = 0.0f;
    if (!surfaceExplorer::applyLocalSurfaceFlowOverlayToSurfaceSample(
            localFlow, surfaceDirectionUnit, filterWidthMeters, false, sample, elevationMeters, &moltenPlateWeight,
            &moltenBulkTemperatureKelvin)) {
        return false;
    }

    contextInOut.soilThicknessMeters = 0.0;
    contextInOut.snowBlanketThicknessMeters = 0.0;
    contextInOut.glacialBlueIceThicknessMeters = 0.0;
    contextInOut.opticalProperties = sample.opticalProperties;
    contextInOut.layerStack = sample.layerStack;
    if (sample.oceanSurfaceDecomposition.hasWater) {
        contextInOut.hasWater = true;
        contextInOut.consolidatedSeaIce = false;
        contextInOut.seaIceBlendWeight = 0.0f;
        contextInOut.stillWaterReferenceElevationMeters = preservedStillWaterReferenceMeters;
        contextInOut.waterSurfaceElevationMeters = preservedWaterSurfaceMeters;
        contextInOut.solidBedElevationMeters =
            clampVolumetricSubmergedBedElevationMeters(sample.oceanSurfaceDecomposition.solidBedElevationMeters,
                                                       preservedStillWaterReferenceMeters, preservedWaterSurfaceMeters);
        contextInOut.waterDepthMeters = std::max(0.0, sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters);
        contextInOut.dryBedAlbedoRgb = sample.oceanSurfaceDecomposition.dryBedAlbedoRgb;
        applySubmergedSeabedWetnessAndAbyssalAlbedo(
            contextInOut, sample.oceanSurfaceDecomposition.seabedWetnessFraction, contextInOut.dryBedAlbedoRgb);
        contextInOut.surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin;
        return true;
    }

    contextInOut.solidBedElevationMeters = elevationMeters + preservedMoltenSlabReliefOffsetMeters;
    if (hasSculptedMoltenSlabRelief) {
        contextInOut.archetypeWorldContext.solidSeabedElevationMeters = elevationMeters;
        contextInOut.archetypeWorldContext.elevationMeters = elevationMeters;
    }
    contextInOut.matteAlbedoRgb = sample.matteAlbedoRgb;
    contextInOut.dryBedAlbedoRgb = sample.matteAlbedoRgb;
    contextInOut.hasWater = false;
    contextInOut.consolidatedSeaIce = false;
    contextInOut.seaIceBlendWeight = 0.0f;
    contextInOut.waterDepthMeters = 0.0;
    contextInOut.stillWaterReferenceElevationMeters = -1.0e6;
    contextInOut.waterSurfaceElevationMeters = -1.0e6;
    const double flowActivity = std::clamp(static_cast<double>(moltenPlateWeight), 0.0, 1.0);
    contextInOut.moltenSuppressionWeight = std::min(
        contextInOut.moltenSuppressionWeight, 1.0 - simulation::math::evaluateSmoothStep(0.0, 0.45, flowActivity));
    float resolvedTemperatureKelvin = sample.surfaceTemperatureKelvin;
    if (moltenPlateWeight > 0.5f) {
        contextInOut.hasAuthoritativeMoltenSurface = true;
        resolvedTemperatureKelvin = localFlow.useUniformAmbientShaderCooling
                                        ? sample.surfaceTemperatureKelvin
                                        : std::max(sample.surfaceTemperatureKelvin, moltenBulkTemperatureKelvin);
    }
    contextInOut.surfaceTemperatureKelvin = resolvedTemperatureKelvin;
    contextInOut.archetypeTemperatureKelvin = resolvedTemperatureKelvin;
    contextInOut.archetypeWorldContext.surfaceTemperatureKelvin = static_cast<double>(resolvedTemperatureKelvin);
    return true;
}

inline bool applyWaterLocalFlowToVolumetricColumn(const surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                                  glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
                                                  VolumetricTerrainColumnContext& contextInOut,
                                                  bool preserveOpenWaterUnderAmbientWaves) noexcept {
    const bool wasWater = contextInOut.hasWater;
    const bool wasConsolidatedSeaIce = wasWater && contextInOut.consolidatedSeaIce;
    const double previousWaterSolidBedElevationMeters = contextInOut.solidBedElevationMeters;
    const double preservedStillWaterReferenceMeters =
        (wasWater && std::isfinite(contextInOut.stillWaterReferenceElevationMeters) &&
         contextInOut.stillWaterReferenceElevationMeters > -5.0e5)
            ? contextInOut.stillWaterReferenceElevationMeters
            : contextInOut.waterSurfaceElevationMeters;
    const double trueBedElevationMeters =
        wasWater ? (contextInOut.waterSurfaceElevationMeters - contextInOut.waterDepthMeters)
                 : contextInOut.solidBedElevationMeters;
    const double preFlowFreeboardMeters =
        wasConsolidatedSeaIce
            ? std::max(0.0, contextInOut.solidBedElevationMeters - contextInOut.waterSurfaceElevationMeters)
            : 0.0;
    const double baseSurfaceElevationMeters =
        wasConsolidatedSeaIce ? contextInOut.solidBedElevationMeters
                              : (wasWater ? contextInOut.waterSurfaceElevationMeters : trueBedElevationMeters);
    double blendedElevationMeters = baseSurfaceElevationMeters;
    double flowBlendWeight = 0.0;
    double dynamicWaterDepthMeters = 0.0;
    double appliedFreeboardMeters = 0.0;
    double appliedDraftMeters = 0.0;
    float blendedTemperatureKelvin = contextInOut.surfaceTemperatureKelvin;
    float breakingFoamFraction = 0.0f;
    float effectiveSeaIceBlend = 0.0f;
    glm::vec3 blendedAlbedo = contextInOut.matteAlbedoRgb;
    surfaceExplorer::OceanAndSeaIceSurfaceDecomposition ocean{
        .solidBedElevationMeters = trueBedElevationMeters,
        .effectiveWaterDepthMeters = contextInOut.waterDepthMeters,
        .planetaryWaterDepthMeters = contextInOut.waterDepthMeters,
        .waterSurfaceReferenceElevationMeters = preservedStillWaterReferenceMeters,
        .seaIceFreeboardDeltaMeters = preFlowFreeboardMeters,
        .seaIceBlendWeight = wasConsolidatedSeaIce ? contextInOut.seaIceBlendWeight : 0.0f,
        .seabedWetnessFraction = contextInOut.seabedWetnessFraction,
        .dryBedAlbedoRgb = contextInOut.dryBedAlbedoRgb,
        .seaIceSurfaceAlbedoRgb = wasConsolidatedSeaIce ? contextInOut.matteAlbedoRgb : glm::vec3{0.0f},
        .hasWater = wasWater,
        .hasNearbyWaterSurface = wasWater,
    };
    if (!surfaceExplorer::sampleLocalSurfaceFlowOverlayWithSeaIce(
            localFlow, ocean, surfaceDirectionUnit, baseSurfaceElevationMeters, contextInOut.surfaceTemperatureKelvin,
            contextInOut.matteAlbedoRgb, blendedElevationMeters, blendedTemperatureKelvin, blendedAlbedo,
            filterWidthMeters, false, &flowBlendWeight, nullptr, &breakingFoamFraction, &effectiveSeaIceBlend,
            &dynamicWaterDepthMeters, &appliedFreeboardMeters, &appliedDraftMeters)) {
        return false;
    }

    const double pureLiquidElevationMeters = blendedElevationMeters - appliedFreeboardMeters;
    const double clampedDepthMeters = surfaceExplorer::clampDynamicWaterDepthOverDryBedMeters(
        localFlow.fluidKind, ocean, dynamicWaterDepthMeters, trueBedElevationMeters, pureLiquidElevationMeters);
    if (clampedDepthMeters > 1.0e-4 && std::isfinite(pureLiquidElevationMeters)) {
        if (!preserveOpenWaterUnderAmbientWaves || wasConsolidatedSeaIce) {
            const double resolvedStillWaterReferenceMeters =
                (wasWater && std::isfinite(preservedStillWaterReferenceMeters)) ? preservedStillWaterReferenceMeters
                                                                                : pureLiquidElevationMeters;
            contextInOut.hasWater = true;
            contextInOut.stillWaterReferenceElevationMeters = resolvedStillWaterReferenceMeters;
            contextInOut.waterSurfaceElevationMeters = pureLiquidElevationMeters;
            contextInOut.waterDepthMeters = std::max(0.0, pureLiquidElevationMeters - trueBedElevationMeters);
            if (wasConsolidatedSeaIce) {
                if (effectiveSeaIceBlend >= volumetricConsolidatedSeaIceThreshold) {
                    contextInOut.consolidatedSeaIce = true;
                    contextInOut.seaIceBlendWeight = std::clamp(effectiveSeaIceBlend, 0.0f, 1.0f);
                    contextInOut.solidBedElevationMeters =
                        pureLiquidElevationMeters + std::max(0.0, appliedFreeboardMeters);
                } else {
                    contextInOut.consolidatedSeaIce = false;
                    contextInOut.seaIceBlendWeight = 0.0f;
                    contextInOut.solidBedElevationMeters = clampVolumetricSubmergedBedElevationMeters(
                        trueBedElevationMeters, resolvedStillWaterReferenceMeters, pureLiquidElevationMeters);
                    applySubmergedSeabedWetnessAndAbyssalAlbedo(contextInOut, contextInOut.seabedWetnessFraction,
                                                                contextInOut.dryBedAlbedoRgb);
                }
            }
        }
    } else {
        contextInOut.hasWater = false;
        contextInOut.consolidatedSeaIce = false;
        contextInOut.seaIceBlendWeight = 0.0f;
        contextInOut.waterDepthMeters = 0.0;
        contextInOut.stillWaterReferenceElevationMeters = -1.0e6;
        contextInOut.waterSurfaceElevationMeters = -1.0e6;
        contextInOut.seabedWetnessFraction = 0.0f;
        if (wasConsolidatedSeaIce) {
            contextInOut.solidBedElevationMeters = trueBedElevationMeters;
            contextInOut.matteAlbedoRgb = contextInOut.dryBedAlbedoRgb;
            contextInOut.opticalProperties.snowIceCover = 0.0f;
            contextInOut.layerStack.snowBlanketFraction = 0.0f;
            contextInOut.layerStack.glacialBlueIceFraction = 0.0f;
        } else if (wasWater) {
            contextInOut.solidBedElevationMeters = trueBedElevationMeters;
            contextInOut.matteAlbedoRgb = contextInOut.dryBedAlbedoRgb;
        }
    }
    return std::abs(contextInOut.solidBedElevationMeters - previousWaterSolidBedElevationMeters) > 1.0e-9 ||
           contextInOut.consolidatedSeaIce != wasConsolidatedSeaIce || contextInOut.hasWater != wasWater;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
