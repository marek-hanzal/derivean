// Cohesive single-owner live-overlay compositor (404 lines): footprint overlap, vertical envelope expansion, and
// per-column live magma/water/bolide/seismic overlay application for 3D volumetric terrain.
#pragma once

#include "math/fn/Smoothstep.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/ApplyLiveSurfaceEditLedgers.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline constexpr std::uint8_t liveOverlayBitBolide = 1U << 0U;
inline constexpr std::uint8_t liveOverlayBitSeismic = 1U << 1U;
inline constexpr std::uint8_t liveOverlayBitMagmaFlow = 1U << 2U;

struct VolumetricLiveOverlayFootprintOverlap {
    bool touchesLiveBolideCraters = false;
    bool touchesLiveSeismicEdits = false;
    bool touchesLiveMagmaFlow = false;

    [[nodiscard]] bool anyActive() const noexcept {
        return touchesLiveBolideCraters || touchesLiveSeismicEdits || touchesLiveMagmaFlow;
    }
};

[[nodiscard]] inline bool hasActiveNonWaterLocalSurfaceFlow(const surfaceExplorer::SurfaceRelief* liveRelief) noexcept {
    return liveRelief != nullptr && liveRelief->localFlow &&
           surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) &&
           !liveRelief->localFlow->ambientOnly &&
           liveRelief->localFlow->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water;
}

[[nodiscard]] inline VolumetricLiveOverlayFootprintOverlap detectVolumetricLiveOverlayFootprintOverlap(
    const surfaceExplorer::SurfaceRelief* liveRelief, const surfaceExplorer::SurfaceExplorer& explorer,
    double radiusMeters, glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) noexcept {
    VolumetricLiveOverlayFootprintOverlap overlap{};
    if (liveRelief == nullptr || !(radiusMeters > 0.0)) {
        return overlap;
    }
    if (liveRelief->liveBolideCraters &&
        surfaceBolides::hasActiveLiveBolideCraters(liveRelief->liveBolideCraters.get())) {
        overlap.touchesLiveBolideCraters = surfaceBolides::chartBoundsOverlapLiveBolideCraters(
            *liveRelief->liveBolideCraters, explorer, radiusMeters, minimumChartMeters, maximumChartMeters);
    }
    if (liveRelief->liveSeismicEdits &&
        seismicMechanics::hasActiveLiveSeismicEdits(liveRelief->liveSeismicEdits.get())) {
        overlap.touchesLiveSeismicEdits = seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
            *liveRelief->liveSeismicEdits, explorer, radiusMeters, minimumChartMeters, maximumChartMeters);
    }
    if (hasActiveNonWaterLocalSurfaceFlow(liveRelief)) {
        overlap.touchesLiveMagmaFlow = surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(
            *liveRelief->localFlow, explorer, radiusMeters, minimumChartMeters, maximumChartMeters);
    }
    return overlap;
}

[[nodiscard]] inline std::uint8_t computeBrickLiveOverlayMask(const surfaceExplorer::SurfaceRelief* liveRelief,
                                                              const surfaceExplorer::SurfaceExplorer& explorer,
                                                              double radiusMeters,
                                                              const VolumetricTerrainBrickKey& brickKey) noexcept {
    if (liveRelief == nullptr || brickKey.brickEdgeMeters == 0U) {
        return 0U;
    }
    const double edgeMeters = static_cast<double>(brickKey.brickEdgeMeters);
    const double borderMeters =
        (edgeMeters / static_cast<double>(volumetricBrickCellsPerSide)) *
        static_cast<double>(volumetricColumnAnchorStrideVoxels * volumetricColumnAnchorBorderRings);
    const VolumetricLiveOverlayFootprintOverlap overlap = detectVolumetricLiveOverlayFootprintOverlap(
        liveRelief, explorer, radiusMeters,
        {static_cast<double>(brickKey.originEastMeters) - borderMeters,
         static_cast<double>(brickKey.originSouthMeters) - borderMeters},
        {static_cast<double>(brickKey.originEastMeters) + edgeMeters + borderMeters,
         static_cast<double>(brickKey.originSouthMeters) + edgeMeters + borderMeters});
    return static_cast<std::uint8_t>((overlap.touchesLiveBolideCraters ? liveOverlayBitBolide : 0U) |
                                     (overlap.touchesLiveSeismicEdits ? liveOverlayBitSeismic : 0U) |
                                     (overlap.touchesLiveMagmaFlow ? liveOverlayBitMagmaFlow : 0U));
}

[[nodiscard]] inline double computeVolumetricLiveOverlayVerticalExpansionMeters(
    const surfaceExplorer::SurfaceRelief* liveRelief, const surfaceExplorer::SurfaceExplorer& explorer,
    double radiusMeters, glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) noexcept {
    if (liveRelief == nullptr || !(radiusMeters > 0.0)) {
        return 0.0;
    }
    double expansionMeters = 0.0;
    if (liveRelief->liveBolideCraters &&
        surfaceBolides::hasActiveLiveBolideCraters(liveRelief->liveBolideCraters.get())) {
        expansionMeters = std::max(expansionMeters, surfaceBolides::computeLiveBolideCraterVerticalExpansionMeters(
                                                        *liveRelief->liveBolideCraters, explorer, radiusMeters,
                                                        minimumChartMeters, maximumChartMeters));
    }
    if (liveRelief->liveSeismicEdits &&
        seismicMechanics::hasActiveLiveSeismicEdits(liveRelief->liveSeismicEdits.get())) {
        expansionMeters = std::max(expansionMeters, seismicMechanics::computeLiveSeismicVerticalExpansionMeters(
                                                        *liveRelief->liveSeismicEdits, explorer, radiusMeters,
                                                        minimumChartMeters, maximumChartMeters));
    }
    if (hasActiveNonWaterLocalSurfaceFlow(liveRelief) &&
        surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(*liveRelief->localFlow, explorer, radiusMeters,
                                                            minimumChartMeters, maximumChartMeters)) {
        expansionMeters = std::max(expansionMeters, 4.0 + liveRelief->localFlow->peakSolidifiedThicknessMeters);
    }
    return expansionMeters;
}

inline void applySubmergedSeabedWetnessAndAbyssalAlbedo(VolumetricTerrainColumnContext& contextInOut,
                                                        float previousSeabedWetnessFraction,
                                                        const glm::vec3& dryBedAlbedoRgb) noexcept {
    const float depthWetnessFraction =
        static_cast<float>(simulation::math::evaluateSmoothStep(0.0, 0.05, contextInOut.waterDepthMeters));
    contextInOut.seabedWetnessFraction =
        std::clamp(std::max(previousSeabedWetnessFraction, depthWetnessFraction), 0.0f, 1.0f);
    const glm::vec3 wettedAlbedoRgb = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(
        dryBedAlbedoRgb, static_cast<double>(contextInOut.seabedWetnessFraction));
    const float abyssalBlendWeight = static_cast<float>(
        simulation::math::evaluateSmoothStep(volumetricAbyssalSeabedBlendStartDepthMeters,
                                             volumetricOpaqueSeabedMaximumDepthMeters, contextInOut.waterDepthMeters));
    contextInOut.matteAlbedoRgb = glm::mix(wettedAlbedoRgb, volumetricDeepOceanAbyssalScatterRgb, abyssalBlendWeight);
}

inline void finalizeLiveEditedVolumetricColumn(VolumetricTerrainColumnContext& contextInOut,
                                               double previousSolidBedElevationMeters,
                                               double preEditTrueBedElevationMeters,
                                               const glm::vec3& preservedDryBedAlbedoRgb, bool hasPreservedDryBedAlbedo,
                                               const glm::vec3& editedAlbedoRgb) noexcept {
    const bool hadWaterSurface = contextInOut.hasWater && std::isfinite(contextInOut.waterSurfaceElevationMeters);
    const bool wasConsolidatedSeaIce = hadWaterSurface && contextInOut.consolidatedSeaIce;
    const bool wasOpenWater = hadWaterSurface && !wasConsolidatedSeaIce;
    const double preservedWaterSurfaceMeters = contextInOut.waterSurfaceElevationMeters;
    const double previousWaterDepthMeters = contextInOut.waterDepthMeters;
    const float previousSeabedWetnessFraction = contextInOut.seabedWetnessFraction;
    const float preservedSeaIceBlendWeight =
        wasConsolidatedSeaIce
            ? std::clamp(std::max(contextInOut.seaIceBlendWeight, volumetricConsolidatedSeaIceThreshold), 0.0f, 1.0f)
            : 0.0f;

    contextInOut.overriddenByLiveSurfaceEdit = true;
    contextInOut.hasAuthoritativeMoltenSurface = false;
    contextInOut.soilThicknessMeters = 0.0;
    contextInOut.snowBlanketThicknessMeters = 0.0;
    contextInOut.glacialBlueIceThicknessMeters = 0.0;

    if (hadWaterSurface && contextInOut.solidBedElevationMeters < preservedWaterSurfaceMeters) {
        contextInOut.consolidatedSeaIce = false;
        contextInOut.seaIceBlendWeight = 0.0f;
        contextInOut.hasWater = true;
        contextInOut.waterSurfaceElevationMeters = preservedWaterSurfaceMeters;
        const double updatedTrueBedElevationMeters =
            wasConsolidatedSeaIce ? std::min(preEditTrueBedElevationMeters, contextInOut.solidBedElevationMeters)
                                  : contextInOut.solidBedElevationMeters;
        if (wasConsolidatedSeaIce) {
            contextInOut.solidBedElevationMeters =
                clampVolumetricSubmergedBedElevationMeters(updatedTrueBedElevationMeters, preservedWaterSurfaceMeters);
        }
        const double geometricDepthMeters = std::max(0.0, preservedWaterSurfaceMeters - updatedTrueBedElevationMeters);
        double updatedDepthMeters = geometricDepthMeters;
        if (wasOpenWater) {
            const double previousGeometricDepthMeters =
                std::max(0.0, preservedWaterSurfaceMeters - previousSolidBedElevationMeters);
            if (previousWaterDepthMeters > previousGeometricDepthMeters + 1.0e-3) {
                const double elevationDeltaMeters =
                    contextInOut.solidBedElevationMeters - previousSolidBedElevationMeters;
                updatedDepthMeters = std::max(geometricDepthMeters, previousWaterDepthMeters - elevationDeltaMeters);
            }
        }
        contextInOut.waterDepthMeters = std::max(0.0, updatedDepthMeters);
        const glm::vec3 updatedDryBedAlbedoRgb =
            (wasConsolidatedSeaIce && hasPreservedDryBedAlbedo) ? preservedDryBedAlbedoRgb : editedAlbedoRgb;
        contextInOut.dryBedAlbedoRgb = updatedDryBedAlbedoRgb;
        applySubmergedSeabedWetnessAndAbyssalAlbedo(contextInOut, previousSeabedWetnessFraction,
                                                    updatedDryBedAlbedoRgb);
        contextInOut.opticalProperties = surfaceExplorer::applyVolcanicOverlaySurfaceOpticalProperties(
            contextInOut.opticalProperties, 1.0f, contextInOut.surfaceTemperatureKelvin);
        surfaceExplorer::applyCoastalSwashSurfaceOpticalProperties(
            contextInOut.opticalProperties, static_cast<double>(contextInOut.seabedWetnessFraction));
        contextInOut.opticalProperties = surfaceExplorer::sanitizeSurfaceOpticalProperties(
            contextInOut.opticalProperties, contextInOut.surfaceTemperatureKelvin);
        contextInOut.layerStack = surfaceExplorer::applyVolcanicOverlayToSurfaceMaterialLayerStack(
            contextInOut.layerStack, contextInOut.matteAlbedoRgb, 1.0f, contextInOut.surfaceTemperatureKelvin);
        contextInOut.layerStack.snowBlanketFraction = 0.0f;
        contextInOut.layerStack.glacialBlueIceFraction = 0.0f;
    } else if (wasConsolidatedSeaIce && preEditTrueBedElevationMeters < preservedWaterSurfaceMeters) {
        contextInOut.hasWater = true;
        contextInOut.consolidatedSeaIce = true;
        contextInOut.seaIceBlendWeight = preservedSeaIceBlendWeight;
        contextInOut.waterSurfaceElevationMeters = preservedWaterSurfaceMeters;
        contextInOut.waterDepthMeters = std::max(0.0, preservedWaterSurfaceMeters - preEditTrueBedElevationMeters);
        contextInOut.seabedWetnessFraction = previousSeabedWetnessFraction;
        if (hasPreservedDryBedAlbedo) {
            contextInOut.dryBedAlbedoRgb = preservedDryBedAlbedoRgb;
        }
        contextInOut.matteAlbedoRgb = editedAlbedoRgb;
        surfaceExplorer::applyRetainedFloatingSeaIceSurfaceOptics(
            editedAlbedoRgb, preservedSeaIceBlendWeight, contextInOut.surfaceTemperatureKelvin,
            contextInOut.opticalProperties, contextInOut.layerStack);
    } else {
        contextInOut.consolidatedSeaIce = false;
        contextInOut.seaIceBlendWeight = 0.0f;
        contextInOut.hasWater = false;
        contextInOut.waterDepthMeters = 0.0;
        contextInOut.waterSurfaceElevationMeters = -1.0e6;
        contextInOut.seabedWetnessFraction = 0.0f;
        contextInOut.dryBedAlbedoRgb = editedAlbedoRgb;
        contextInOut.matteAlbedoRgb = editedAlbedoRgb;
        contextInOut.opticalProperties = surfaceExplorer::applyVolcanicOverlaySurfaceOpticalProperties(
            contextInOut.opticalProperties, 1.0f, contextInOut.surfaceTemperatureKelvin);
        contextInOut.layerStack = surfaceExplorer::applyVolcanicOverlayToSurfaceMaterialLayerStack(
            contextInOut.layerStack, contextInOut.matteAlbedoRgb, 1.0f, contextInOut.surfaceTemperatureKelvin);
    }
}

// Applies active live surface modifiers (localized magma flow, bolide craters, deposited bolide voxels, seismic
// fissures, rockfall carves, and deposited seismic talus) in canonical order onto an evaluated volumetric column.
// Liquid water flows leave solidBedElevationMeters intact while refreshing waterSurfaceElevationMeters when active.
inline bool applyVolumetricLiveReliefOverlaysToColumn(const surfaceExplorer::SurfaceRelief* liveRelief,
                                                      glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
                                                      bool includeDepositedVoxels,
                                                      VolumetricTerrainColumnContext& contextInOut,
                                                      const glm::vec3* dryBedAlbedoRgb = nullptr) noexcept {
    if (liveRelief == nullptr) {
        return false;
    }
    bool modified = false;

    if (liveRelief->localFlow && surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) &&
        !liveRelief->localFlow->ambientOnly) {
        const auto& localFlow = *liveRelief->localFlow;
        if (localFlow.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water) {
            surfaceExplorer::SurfaceMaterialSample sample{
                .surfaceTemperatureKelvin = contextInOut.surfaceTemperatureKelvin,
                .matteAlbedoRgb = contextInOut.matteAlbedoRgb,
                .opticalProperties = contextInOut.opticalProperties,
                .layerStack = contextInOut.layerStack,
            };
            double elevationMeters = contextInOut.solidBedElevationMeters;
            float moltenPlateWeight = 0.0f;
            float moltenBulkTemperatureKelvin = 0.0f;
            if (surfaceExplorer::applyLocalSurfaceFlowOverlayToSurfaceSample(
                    localFlow, surfaceDirectionUnit, filterWidthMeters, false, sample, elevationMeters,
                    &moltenPlateWeight, &moltenBulkTemperatureKelvin)) {
                contextInOut.solidBedElevationMeters = elevationMeters;
                contextInOut.matteAlbedoRgb = sample.matteAlbedoRgb;
                contextInOut.dryBedAlbedoRgb = sample.matteAlbedoRgb;
                contextInOut.opticalProperties = sample.opticalProperties;
                contextInOut.layerStack = sample.layerStack;
                contextInOut.hasWater = false;
                contextInOut.consolidatedSeaIce = false;
                contextInOut.seaIceBlendWeight = 0.0f;
                contextInOut.waterDepthMeters = 0.0;
                contextInOut.waterSurfaceElevationMeters = -1.0e6;
                contextInOut.soilThicknessMeters = 0.0;
                contextInOut.snowBlanketThicknessMeters = 0.0;
                contextInOut.glacialBlueIceThicknessMeters = 0.0;
                const double flowActivity = std::clamp(static_cast<double>(moltenPlateWeight), 0.0, 1.0);
                contextInOut.moltenSuppressionWeight =
                    std::min(contextInOut.moltenSuppressionWeight,
                             1.0 - simulation::math::evaluateSmoothStep(0.0, 0.45, flowActivity));
                if (moltenPlateWeight > 0.5f) {
                    contextInOut.hasAuthoritativeMoltenSurface = true;
                    contextInOut.surfaceTemperatureKelvin =
                        localFlow.useUniformAmbientShaderCooling
                            ? sample.surfaceTemperatureKelvin
                            : std::max(sample.surfaceTemperatureKelvin, moltenBulkTemperatureKelvin);
                } else {
                    contextInOut.surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin;
                }
                modified = true;
            }
        } else {
            const bool wasConsolidatedSeaIce = contextInOut.hasWater && contextInOut.consolidatedSeaIce;
            const double trueBedElevationMeters =
                contextInOut.hasWater ? (contextInOut.waterSurfaceElevationMeters - contextInOut.waterDepthMeters)
                                      : contextInOut.solidBedElevationMeters;
            const double preFlowFreeboardMeters =
                wasConsolidatedSeaIce
                    ? std::max(0.0, contextInOut.solidBedElevationMeters - contextInOut.waterSurfaceElevationMeters)
                    : 0.0;
            const double baseSurfaceElevationMeters =
                wasConsolidatedSeaIce
                    ? contextInOut.solidBedElevationMeters
                    : (contextInOut.hasWater ? contextInOut.waterSurfaceElevationMeters : trueBedElevationMeters);
            double blendedElevationMeters = baseSurfaceElevationMeters;
            double flowBlendWeight = 0.0, dynamicWaterDepthMeters = 0.0, appliedFreeboardMeters = 0.0,
                   appliedDraftMeters = 0.0;
            float blendedTemperatureKelvin = contextInOut.surfaceTemperatureKelvin, breakingFoamFraction = 0.0f,
                  effectiveSeaIceBlend = 0.0f;
            glm::vec3 blendedAlbedo = contextInOut.matteAlbedoRgb;
            surfaceExplorer::OceanAndSeaIceSurfaceDecomposition ocean{
                .solidBedElevationMeters = trueBedElevationMeters,
                .effectiveWaterDepthMeters = contextInOut.waterDepthMeters,
                .planetaryWaterDepthMeters = contextInOut.waterDepthMeters,
                .waterSurfaceReferenceElevationMeters = contextInOut.waterSurfaceElevationMeters,
                .seaIceFreeboardDeltaMeters = preFlowFreeboardMeters,
                .seaIceBlendWeight = wasConsolidatedSeaIce ? contextInOut.seaIceBlendWeight : 0.0f,
                .seabedWetnessFraction = contextInOut.seabedWetnessFraction,
                .dryBedAlbedoRgb = contextInOut.dryBedAlbedoRgb,
                .seaIceSurfaceAlbedoRgb = wasConsolidatedSeaIce ? contextInOut.matteAlbedoRgb : glm::vec3{0.0f},
                .hasWater = contextInOut.hasWater,
                .hasNearbyWaterSurface = contextInOut.hasWater,
            };
            if (surfaceExplorer::sampleLocalSurfaceFlowOverlayWithSeaIce(
                    localFlow, ocean, surfaceDirectionUnit, baseSurfaceElevationMeters,
                    contextInOut.surfaceTemperatureKelvin, contextInOut.matteAlbedoRgb, blendedElevationMeters,
                    blendedTemperatureKelvin, blendedAlbedo, filterWidthMeters, false, &flowBlendWeight, nullptr,
                    &breakingFoamFraction, &effectiveSeaIceBlend, &dynamicWaterDepthMeters, &appliedFreeboardMeters,
                    &appliedDraftMeters)) {
                const double pureLiquidElevationMeters = blendedElevationMeters - appliedFreeboardMeters;
                const double clampedDepthMeters = surfaceExplorer::clampDynamicWaterDepthOverDryBedMeters(
                    localFlow.fluidKind, ocean, dynamicWaterDepthMeters, trueBedElevationMeters,
                    pureLiquidElevationMeters);
                if (clampedDepthMeters > 1.0e-4 && std::isfinite(pureLiquidElevationMeters)) {
                    contextInOut.hasWater = true;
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
                                trueBedElevationMeters, pureLiquidElevationMeters);
                            applySubmergedSeabedWetnessAndAbyssalAlbedo(
                                contextInOut, contextInOut.seabedWetnessFraction, contextInOut.dryBedAlbedoRgb);
                        }
                    }
                } else {
                    contextInOut.hasWater = false;
                    contextInOut.consolidatedSeaIce = false;
                    contextInOut.seaIceBlendWeight = 0.0f;
                    contextInOut.waterDepthMeters = 0.0;
                    contextInOut.waterSurfaceElevationMeters = -1.0e6;
                    contextInOut.seabedWetnessFraction = 0.0f;
                    if (wasConsolidatedSeaIce) {
                        contextInOut.solidBedElevationMeters = trueBedElevationMeters;
                        contextInOut.matteAlbedoRgb = contextInOut.dryBedAlbedoRgb;
                        contextInOut.opticalProperties.snowIceCover = 0.0f;
                    }
                }
            }
        }
    }

    const double previousSolidBedElevationMeters = contextInOut.solidBedElevationMeters;
    const bool hadWaterSurfaceBeforeLiveEdit =
        contextInOut.hasWater && std::isfinite(contextInOut.waterSurfaceElevationMeters);
    const double preEditTrueBedElevationMeters =
        hadWaterSurfaceBeforeLiveEdit
            ? (contextInOut.waterSurfaceElevationMeters - std::max(0.0, contextInOut.waterDepthMeters))
            : previousSolidBedElevationMeters;
    const bool hadOpenWaterBeforeLiveEdit = hadWaterSurfaceBeforeLiveEdit && !contextInOut.consolidatedSeaIce;
    const glm::vec3 preservedDryBedAlbedoRgb =
        dryBedAlbedoRgb != nullptr ? *dryBedAlbedoRgb : contextInOut.dryBedAlbedoRgb;
    const bool hasPreservedDryBedAlbedo = glm::dot(preservedDryBedAlbedoRgb, preservedDryBedAlbedoRgb) > 1.0e-12f;
    glm::vec3 editedAlbedoRgb = (hadOpenWaterBeforeLiveEdit && hasPreservedDryBedAlbedo) ? preservedDryBedAlbedoRgb
                                                                                         : contextInOut.matteAlbedoRgb;
    bool liveSurfaceEdited = false;

    if (liveRelief->liveBolideCraters &&
        surfaceBolides::hasActiveLiveBolideCraters(liveRelief->liveBolideCraters.get()) &&
        surfaceBolides::applyLiveBolideCraterLedgerOverlay(
            *liveRelief->liveBolideCraters, surfaceDirectionUnit, contextInOut.solidBedElevationMeters,
            contextInOut.surfaceTemperatureKelvin, editedAlbedoRgb, includeDepositedVoxels)) {
        liveSurfaceEdited = true;
    }

    if (liveRelief->liveSeismicEdits &&
        seismicMechanics::hasActiveLiveSeismicEdits(liveRelief->liveSeismicEdits.get()) &&
        seismicMechanics::applyLiveSeismicLedgerOverlay(
            *liveRelief->liveSeismicEdits, surfaceDirectionUnit, contextInOut.solidBedElevationMeters,
            contextInOut.surfaceTemperatureKelvin, editedAlbedoRgb, includeDepositedVoxels)) {
        liveSurfaceEdited = true;
    }

    if (liveSurfaceEdited) {
        finalizeLiveEditedVolumetricColumn(contextInOut, previousSolidBedElevationMeters, preEditTrueBedElevationMeters,
                                           preservedDryBedAlbedoRgb, hasPreservedDryBedAlbedo, editedAlbedoRgb);
        modified = true;
    }

    return modified;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
