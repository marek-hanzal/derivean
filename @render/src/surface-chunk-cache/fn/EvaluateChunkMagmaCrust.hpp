#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct ChunkMagmaCrustContext {
    double planetRadiusMeters = 6'371'000.0;
    double solidusTemperatureKelvin = engine::surfaceExplorer::defaultMagmaCrustSolidusKelvin;
    double liquidusTemperatureKelvin = engine::surfaceExplorer::defaultMagmaCrustLiquidusKelvin;
    double elapsedSeconds = 0.0;
    std::uint64_t worldCrustSeed = 0U;
    bool enabled = false;
};

[[nodiscard]] inline ChunkMagmaCrustContext makeChunkMagmaCrustContext(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary, double radiusMeters) noexcept {
    ChunkMagmaCrustContext context{};
    if (planetary == nullptr) {
        return context;
    }
    context.planetRadiusMeters = radiusMeters > 0.0 ? radiusMeters : planetary->referenceRadiusMeters;
    const auto* localFlow = relief.localFlow.get();
    if (localFlow != nullptr && localFlow->ambientSkinSolidusKelvin > 0.0 &&
        localFlow->ambientSkinLiquidusKelvin > localFlow->ambientSkinSolidusKelvin) {
        context.solidusTemperatureKelvin = localFlow->ambientSkinSolidusKelvin;
        context.liquidusTemperatureKelvin = localFlow->ambientSkinLiquidusKelvin;
    }
    if (localFlow != nullptr && std::isfinite(localFlow->sessionElapsedSeconds) &&
        localFlow->sessionElapsedSeconds > 0.0) {
        context.elapsedSeconds = localFlow->sessionElapsedSeconds;
    }
    const std::uint64_t planetarySeed =
        planetary->sourceRunIdentity ^ (planetary->sourceMatterRevision * 0x9E3779B97F4A7C15ULL);
    context.worldCrustSeed =
        (localFlow != nullptr && localFlow->worldCrustSeed != 0U) ? localFlow->worldCrustSeed : planetarySeed;
    context.enabled =
        planetary->sourceRunIdentity != 0U || (localFlow != nullptr && !localFlow->useUniformAmbientShaderCooling &&
                                               localFlow->ambientSkinSolidusKelvin > 0.0);
    return context;
}

[[nodiscard]] inline bool planetaryHasAnyMoltenSurface(const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                                       double solidusTemperatureKelvin) noexcept {
    if (planetary == nullptr || planetary->cellSurfaceTemperaturesKelvin.empty() || !(solidusTemperatureKelvin > 0.0)) {
        return false;
    }
    if (planetary->isUniformTemperature) {
        return static_cast<double>(planetary->cellSurfaceTemperaturesKelvin.front()) > solidusTemperatureKelvin;
    }
    return std::ranges::any_of(planetary->cellSurfaceTemperaturesKelvin,
                               [solidusTemperatureKelvin](float kelvin) noexcept {
                                   return static_cast<double>(kelvin) > solidusTemperatureKelvin;
                               });
}

[[nodiscard]] inline std::uint64_t computeStaticChunkMagmaCrustEpoch(float chunkEdgeMeters,
                                                                     double elapsedSeconds) noexcept {
    const double refreshSeconds = chunkEdgeMeters <= 128.0f
                                      ? engine::surfaceExplorer::nearStaticMagmaCrustRefreshSeconds
                                      : engine::surfaceExplorer::farStaticMagmaCrustRefreshSeconds;
    return static_cast<std::uint64_t>(std::floor(std::max(0.0, elapsedSeconds) / refreshSeconds));
}

[[nodiscard]] inline bool applyChunkMagmaCrustToPlanetarySample(const ChunkMagmaCrustContext& context,
                                                                glm::dvec3 surfaceDirectionUnit,
                                                                double filterWidthMeters,
                                                                engine::surfaceExplorer::SurfaceMaterialSample& sample,
                                                                double& elevationMetersInOut) noexcept {
    if (!context.enabled ||
        !(static_cast<double>(sample.surfaceTemperatureKelvin) >
          (context.solidusTemperatureKelvin - engine::surfaceExplorer::magmaCrustQuenchedCollarSpanKelvin))) {
        return false;
    }
    const engine::surfaceExplorer::MagmaOceanCrustSample crust = engine::surfaceExplorer::evaluateMagmaOceanCrust(
        engine::surfaceExplorer::MagmaOceanCrustQuery{
            .surfaceDirectionUnit = surfaceDirectionUnit,
            .planetRadiusMeters = context.planetRadiusMeters,
            .bulkTemperatureKelvin = static_cast<double>(sample.surfaceTemperatureKelvin),
            .solidusTemperatureKelvin = context.solidusTemperatureKelvin,
            .liquidusTemperatureKelvin = context.liquidusTemperatureKelvin,
            .elapsedSeconds = context.elapsedSeconds,
            .filterWidthMeters = filterWidthMeters,
            .worldCrustSeed = context.worldCrustSeed,
            .assumeGlobalOceanDepthAndMelt = true,
        },
        sample.matteAlbedoRgb);
    if (!(crust.crustActivityWeight > 1.0e-5f)) {
        return false;
    }
    elevationMetersInOut += crust.elevationDeltaMeters;
    sample.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(elevationMetersInOut);
    sample.surfaceTemperatureKelvin = crust.surfaceTemperatureKelvin;
    sample.matteAlbedoRgb = crust.matteAlbedoRgb;
    sample.stratigraphy.valid = false;
    return true;
}

// Samples planetary relief dual-stage, applies horizon-unified magma-ocean crust strictly to pre-bolide molten
// planetary state, and then applies active live bolide craters (so fresh 2,200 K night craters on cold continents
// never trigger basaltic magma-ocean crust darkening).
[[nodiscard]] inline engine::surfaceExplorer::DualStageSurfaceMaterialSample
sampleStaticPlanetaryDualStageWithMagmaCrust(const engine::surfaceExplorer::SurfaceRelief& relief,
                                             const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                             glm::dvec3 surfaceDirectionUnit, std::uint32_t& hintTriangleIndex,
                                             engine::surfaceExplorer::PlanetaryCascadeEvaluationMode evaluationMode,
                                             bool cacheOnlyNonBlocking,
                                             engine::surfaceExplorer::PlanetaryCascadeTileFootprint* tileFootprint,
                                             bool usesReliefOverlay, const ChunkMagmaCrustContext& crustContext,
                                             double filterWidthMeters, bool includeDepositedBolideVoxels,
                                             bool& appliedAnyMagmaCrustInOut) {
    auto dualSample = engine::surfaceExplorer::samplePlanetarySurfaceDualStageWithHint(
        planetary, surfaceDirectionUnit, hintTriangleIndex, evaluationMode, cacheOnlyNonBlocking, tileFootprint);
    const bool hasLiveFlowOverlay = usesReliefOverlay && relief.localFlow && !relief.localFlow->ambientOnly &&
                                    engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow);
    bool appliedLocalFlow = false;
    if (hasLiveFlowOverlay) {
        const auto applyFlowOverlay = [&](engine::surfaceExplorer::SurfaceMaterialSample& stageSample,
                                          double& stageElevationMeters) noexcept -> bool {
            double blendedElevation = stageElevationMeters;
            float blendedTemperature = stageSample.surfaceTemperatureKelvin;
            glm::vec3 blendedAlbedo = stageSample.matteAlbedoRgb;
            if (!engine::surfaceExplorer::sampleLocalSurfaceFlowOverlay(
                    *relief.localFlow, surfaceDirectionUnit, stageElevationMeters, stageSample.surfaceTemperatureKelvin,
                    stageSample.matteAlbedoRgb, blendedElevation, blendedTemperature, blendedAlbedo,
                    filterWidthMeters)) {
                return false;
            }
            stageElevationMeters = blendedElevation;
            stageSample.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(blendedElevation);
            stageSample.surfaceTemperatureKelvin = blendedTemperature;
            stageSample.matteAlbedoRgb = blendedAlbedo;
            stageSample.stratigraphy.valid = false;
            return true;
        };
        appliedLocalFlow = applyFlowOverlay(dualSample.primary, dualSample.primaryElevationMeters);
        if (appliedLocalFlow) {
            if (dualSample.hasDistinctSecondary) {
                static_cast<void>(applyFlowOverlay(dualSample.secondary, dualSample.secondaryElevationMeters));
            } else {
                dualSample.secondary = dualSample.primary;
                dualSample.secondaryElevationMeters = dualSample.primaryElevationMeters;
            }
        }
    }
    if (!appliedLocalFlow) {
        const bool primaryApplied =
            applyChunkMagmaCrustToPlanetarySample(crustContext, surfaceDirectionUnit, filterWidthMeters,
                                                  dualSample.primary, dualSample.primaryElevationMeters);
        appliedAnyMagmaCrustInOut = appliedAnyMagmaCrustInOut || primaryApplied;
        if (dualSample.hasDistinctSecondary) {
            const bool secondaryApplied =
                applyChunkMagmaCrustToPlanetarySample(crustContext, surfaceDirectionUnit, filterWidthMeters,
                                                      dualSample.secondary, dualSample.secondaryElevationMeters);
            appliedAnyMagmaCrustInOut = appliedAnyMagmaCrustInOut || secondaryApplied;
        } else if (primaryApplied) {
            dualSample.secondary = dualSample.primary;
            dualSample.secondaryElevationMeters = dualSample.primaryElevationMeters;
        }
    }

    if (usesReliefOverlay && relief.liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
        const auto applyBolideOverlay = [&](engine::surfaceExplorer::SurfaceMaterialSample& stageSample,
                                            double& stageElevationMeters) noexcept {
            if (engine::surfaceBolides::applyLiveBolideCraterLedgerOverlay(
                    *relief.liveBolideCraters, surfaceDirectionUnit, stageElevationMeters,
                    stageSample.surfaceTemperatureKelvin, stageSample.matteAlbedoRgb, includeDepositedBolideVoxels)) {
                stageSample.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(stageElevationMeters);
                stageSample.stratigraphy.valid = false;
            }
        };
        applyBolideOverlay(dualSample.primary, dualSample.primaryElevationMeters);
        if (dualSample.hasDistinctSecondary) {
            applyBolideOverlay(dualSample.secondary, dualSample.secondaryElevationMeters);
        } else {
            dualSample.secondary = dualSample.primary;
            dualSample.secondaryElevationMeters = dualSample.primaryElevationMeters;
        }
    }
    if (usesReliefOverlay && relief.liveSeismicEdits &&
        engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        const auto applySeismicOverlay = [&](engine::surfaceExplorer::SurfaceMaterialSample& stageSample,
                                             double& stageElevationMeters) noexcept {
            if (engine::seismicMechanics::applyLiveSeismicLedgerOverlay(
                    *relief.liveSeismicEdits, surfaceDirectionUnit, stageElevationMeters,
                    stageSample.surfaceTemperatureKelvin, stageSample.matteAlbedoRgb, includeDepositedBolideVoxels)) {
                stageSample.column = engine::surfaceExplorer::makeSurfaceVoxelColumn(stageElevationMeters);
                stageSample.stratigraphy.valid = false;
            }
        };
        applySeismicOverlay(dualSample.primary, dualSample.primaryElevationMeters);
        if (dualSample.hasDistinctSecondary) {
            applySeismicOverlay(dualSample.secondary, dualSample.secondaryElevationMeters);
        } else {
            dualSample.secondary = dualSample.primary;
            dualSample.secondaryElevationMeters = dualSample.primaryElevationMeters;
        }
    }
    return dualSample;
}

} // namespace derivean::render::world
