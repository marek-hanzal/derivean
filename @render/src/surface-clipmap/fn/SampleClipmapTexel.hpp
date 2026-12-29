#pragma once

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/fn/EncodeHalfFloat.hpp"
#include "surface-clipmap/fn/EvaluateClipmapArchetypeElevation.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/ApplyLiveSurfaceEditLedgers.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

[[nodiscard]] inline std::uint8_t encodeLinearAlbedoChannelByte(float linearChannel) noexcept {
    const float clamped = std::clamp(linearChannel, 0.0f, 1.0f);
    return static_cast<std::uint8_t>(std::lround(std::sqrt(clamped) * 255.0f));
}

// Samples authoritative terrain elevation, strictly matte linear diffuse albedo, and physical Planck blackbody
// emission directly from SurfaceRelief (unified L_surface crustal relief, active LocalSurfaceFlowSnapshot, active
// live bolide craters, and active live seismic fissures/landslides).
inline void sampleSurfaceClipmapTexel(
    const engine::surfaceExplorer::SurfaceRelief* relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeFlow, bool sampleActiveFlow,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 chartMeters,
    double baseElevationMeters, std::uint32_t& hintTriangleIndex, std::uint16_t* destinationFourHalfs,
    std::uint8_t* destinationAlbedoFourBytes,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr,
    bool sampleLiveBolides = true, double filterWidthMeters = 0.25, bool sampleLiveSeismicEdits = true) noexcept {
    using namespace engine::surfaceExplorer;

    double elevationMeters = relief != nullptr ? surfaceVoxelColumnElevationMeters(relief->reference) : 0.0;
    float skinTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedo{0.18f, 0.17f, 0.16f};
    ImpactCraterOpticalState impactCraterOptical{};
    OceanAndSeaIceSurfaceDecomposition oceanSurfaceDecomposition{};
    SurfaceOpticalProperties opticalProperties{};
    glm::dvec3 cachedDirection{0.0};
    bool hasDirection = false;
    const auto resolveDirection = [&]() noexcept -> glm::dvec3 {
        if (!hasDirection) {
            cachedDirection = computeSurfaceChartDirection(explorer, chartMeters, radiusMeters);
            hasDirection = true;
        }
        return cachedDirection;
    };

    if (planetary != nullptr) {
        const bool hasAlbedos = planetary->cellMatteAlbedoRgb.size() == planetary->cellElevationsMeters.size();
        if (planetary->isUniformElevation && planetary->isUniformTemperature && !hasAlbedos &&
            !planetary->hasImpactCraters && !planetary->hasSolidifiedBasaltCrust && !planetary->processFields.valid) {
            elevationMeters = planetary->cellElevationsMeters.front();
            skinTemperatureKelvin = readPlanetaryCellTemperatureKelvin(*planetary, 0U);
        } else {
            const glm::dvec3 direction = resolveDirection();
            const auto sample =
                samplePlanetarySurfaceWithHint(*planetary, direction, hintTriangleIndex, &elevationMeters, nullptr,
                                               regionalImpactCraters, false, singleTriangleRegion, filterWidthMeters);
            skinTemperatureKelvin = sample.surfaceTemperatureKelvin;
            matteAlbedo = sample.matteAlbedoRgb;
            impactCraterOptical = sample.impactCraterOptical;
            oceanSurfaceDecomposition = sample.oceanSurfaceDecomposition;
            opticalProperties = sample.opticalProperties;
            applyClipmapArchetypeElevationIfApplicable(*planetary, direction, radiusMeters, filterWidthMeters,
                                                       oceanSurfaceDecomposition, hintTriangleIndex,
                                                       regionalImpactCraters, singleTriangleRegion, elevationMeters);
        }
    }

    if (activeFlow != nullptr) {
        skinTemperatureKelvin = evaluateAmbientQuiescentSkinTemperatureKelvin(*activeFlow, skinTemperatureKelvin);
        if (sampleActiveFlow) {
            const glm::dvec3 direction = resolveDirection();
            if (activeFlow->fluidKind != SurfaceFlowFluidKind::Water) {
                SurfaceMaterialSample flowSample{
                    .surfaceTemperatureKelvin = skinTemperatureKelvin,
                    .matteAlbedoRgb = matteAlbedo,
                    .impactCraterOptical = impactCraterOptical,
                    .oceanSurfaceDecomposition = oceanSurfaceDecomposition,
                    .opticalProperties = opticalProperties,
                };
                if (applyLocalSurfaceFlowOverlayToSurfaceSample(*activeFlow, direction, 0.25, false, flowSample,
                                                                elevationMeters)) {
                    skinTemperatureKelvin = flowSample.surfaceTemperatureKelvin;
                    matteAlbedo = flowSample.matteAlbedoRgb;
                    impactCraterOptical = flowSample.impactCraterOptical;
                    oceanSurfaceDecomposition = flowSample.oceanSurfaceDecomposition;
                    opticalProperties = flowSample.opticalProperties;
                }
            } else {
                double blendedElevationMeters = elevationMeters;
                float blendedTemperatureKelvin = skinTemperatureKelvin;
                glm::vec3 blendedAlbedo = matteAlbedo;
                double flowBlendWeight = 0.0;
                double dynamicWaterDepthMeters = 0.0;
                double appliedFreeboardMeters = 0.0;
                float effectiveSeaIceBlend = 0.0f;
                glm::vec3 flowPatchAlbedo{0.0f};
                if (sampleLocalSurfaceFlowOverlayWithSeaIce(
                        *activeFlow, oceanSurfaceDecomposition, direction, elevationMeters, skinTemperatureKelvin,
                        matteAlbedo, blendedElevationMeters, blendedTemperatureKelvin, blendedAlbedo, 0.25, false,
                        &flowBlendWeight, &flowPatchAlbedo, nullptr, &effectiveSeaIceBlend, &dynamicWaterDepthMeters,
                        &appliedFreeboardMeters)) {
                    const double pureLiquidWaterElevationMeters = blendedElevationMeters - appliedFreeboardMeters;
                    const double rawDynamicWaterDepthMeters = dynamicWaterDepthMeters;
                    dynamicWaterDepthMeters = clampDynamicWaterDepthOverDryBedMeters(
                        activeFlow->fluidKind, oceanSurfaceDecomposition, rawDynamicWaterDepthMeters, elevationMeters,
                        pureLiquidWaterElevationMeters);
                    if (!oceanSurfaceDecomposition.hasWater && !(dynamicWaterDepthMeters > 1.0e-4)) {
                        const bool isDryCoastalWaterCell = !(rawDynamicWaterDepthMeters > 0.0);
                        applyDryAboveWaterlineCapillarySwashToSurface(oceanSurfaceDecomposition, elevationMeters,
                                                                      pureLiquidWaterElevationMeters,
                                                                      isDryCoastalWaterCell, blendedTemperatureKelvin,
                                                                      flowBlendWeight, matteAlbedo, opticalProperties);
                    } else if (oceanSurfaceDecomposition.hasWater && !(dynamicWaterDepthMeters > 1.0e-4)) {
                        // Coastal SWE drawdown exposed dry seabed: restore solid seabed elevation and dry bed albedo
                        // instead of baking drained SWE water surface elevation and dark open-water RGB.
                        elevationMeters = std::isfinite(oceanSurfaceDecomposition.solidBedElevationMeters)
                                              ? oceanSurfaceDecomposition.solidBedElevationMeters
                                              : blendedElevationMeters;
                        matteAlbedo = glm::dot(oceanSurfaceDecomposition.dryBedAlbedoRgb,
                                               oceanSurfaceDecomposition.dryBedAlbedoRgb) > 1.0e-12f
                                          ? oceanSurfaceDecomposition.dryBedAlbedoRgb
                                          : blendedAlbedo;
                        skinTemperatureKelvin = blendedTemperatureKelvin;
                        opticalProperties.snowIceCover = 0.0f;
                        opticalProperties.wetness = 0.0f;
                        oceanSurfaceDecomposition = {};
                    } else {
                        // Store wave-free equilibrium sea level for open liquid ocean cells so transient SWE wave
                        // crests frozen in the static clipmap never self-shelter downwind far-field ocean waves;
                        // preserve full elevation for solid terrain, coastal cliffs, and floating sea-ice floes.
                        const bool isOpenLiquidOceanCell = oceanSurfaceDecomposition.hasWater &&
                                                           dynamicWaterDepthMeters > 1.0e-4 &&
                                                           !(appliedFreeboardMeters > 1.0e-4);
                        const double nextElevationMeters =
                            isOpenLiquidOceanCell ? oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters
                                                  : blendedElevationMeters;
                        if (!(dynamicWaterDepthMeters > 1.0e-4)) {
                            oceanSurfaceDecomposition = {};
                        } else {
                            if (!oceanSurfaceDecomposition.hasWater) {
                                oceanSurfaceDecomposition.solidBedElevationMeters = elevationMeters;
                                oceanSurfaceDecomposition.dryBedAlbedoRgb = matteAlbedo;
                                oceanSurfaceDecomposition.hasWater = true;
                                oceanSurfaceDecomposition.hasNearbyWaterSurface = true;
                                oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters =
                                    pureLiquidWaterElevationMeters;
                                oceanSurfaceDecomposition.liquidWaveDisplacementMeters = 0.0;
                            } else {
                                oceanSurfaceDecomposition.liquidWaveDisplacementMeters =
                                    isOpenLiquidOceanCell
                                        ? 0.0
                                        : (pureLiquidWaterElevationMeters -
                                           oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters);
                            }
                            oceanSurfaceDecomposition.effectiveWaterDepthMeters = dynamicWaterDepthMeters;
                            oceanSurfaceDecomposition.seaIceFreeboardDeltaMeters = appliedFreeboardMeters;
                            oceanSurfaceDecomposition.seaIceBlendWeight = effectiveSeaIceBlend;
                        }
                        elevationMeters = nextElevationMeters;
                        skinTemperatureKelvin = blendedTemperatureKelvin;
                        matteAlbedo = blendedAlbedo;
                        if (impactCraterOptical.active) {
                            impactCraterOptical.overlayBlendWeight =
                                std::clamp(static_cast<float>(flowBlendWeight), 0.0f, 1.0f);
                            impactCraterOptical.overlayAlbedoRgb = flowPatchAlbedo;
                        }
                    }
                }
            }
        }
    }

    const bool hasActiveBolideEdits =
        sampleLiveBolides && relief != nullptr && relief->liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get());
    const bool hasActiveSeismicEdits =
        sampleLiveSeismicEdits && relief != nullptr && relief->liveSeismicEdits &&
        engine::seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get());
    if (hasActiveBolideEdits || hasActiveSeismicEdits) {
        const glm::dvec3 direction = resolveDirection();
        SurfaceMaterialSample liveSample{
            .surfaceTemperatureKelvin = skinTemperatureKelvin,
            .matteAlbedoRgb = matteAlbedo,
            .impactCraterOptical = impactCraterOptical,
            .oceanSurfaceDecomposition = oceanSurfaceDecomposition,
            .opticalProperties = opticalProperties,
        };
        if (applyLiveSurfaceEditLedgersToSample(*relief, direction, false, liveSample, elevationMeters,
                                                hasActiveSeismicEdits)) {
            skinTemperatureKelvin = liveSample.surfaceTemperatureKelvin;
            matteAlbedo = liveSample.matteAlbedoRgb;
            impactCraterOptical = liveSample.impactCraterOptical;
            oceanSurfaceDecomposition = liveSample.oceanSurfaceDecomposition;
            opticalProperties = liveSample.opticalProperties;
        }
    }

    glm::vec3 emissionRadiance{0.0f, 0.0f, 0.0f};
    if (skinTemperatureKelvin >= surfaceClipmapEmissionMinimumTemperatureKelvin) {
        emissionRadiance = computePhysicalBlackbodyLinearColor(static_cast<double>(skinTemperatureKelvin)) *
                           referenceSilicateThermalEmissivity;
    }

    destinationFourHalfs[0] =
        encodeSinglePrecisionToHalfBits(static_cast<float>(elevationMeters - baseElevationMeters));
    destinationFourHalfs[1] = encodeSinglePrecisionToHalfBits(emissionRadiance.r);
    destinationFourHalfs[2] = encodeSinglePrecisionToHalfBits(emissionRadiance.g);
    destinationFourHalfs[3] = encodeSinglePrecisionToHalfBits(emissionRadiance.b);
    destinationAlbedoFourBytes[0] = encodeLinearAlbedoChannelByte(matteAlbedo.r);
    destinationAlbedoFourBytes[1] = encodeLinearAlbedoChannelByte(matteAlbedo.g);
    destinationAlbedoFourBytes[2] = encodeLinearAlbedoChannelByte(matteAlbedo.b);
    destinationAlbedoFourBytes[3] = 255U;
}

} // namespace derivean::render::world
