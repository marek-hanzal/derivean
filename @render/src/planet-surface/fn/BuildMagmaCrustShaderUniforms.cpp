#include "planet-surface/fn/BuildMagmaCrustShaderUniforms.hpp"

#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-relief/constant/MagmaOceanCrustConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {
namespace {

void splitWorldPointForLatticePeriod(const glm::dvec3& worldMeters, double periodMeters, glm::ivec4& cellOut,
                                     glm::vec4& fractionAndFourthLaneOut, float fourthLaneValue) noexcept {
    const double inversePeriod = 1.0 / periodMeters;
    const glm::dvec3 scaled = worldMeters * inversePeriod;
    const glm::dvec3 floored = glm::floor(scaled);
    const glm::vec3 fraction = glm::vec3(scaled - floored);
    cellOut = {static_cast<std::int32_t>(floored.x), static_cast<std::int32_t>(floored.y),
               static_cast<std::int32_t>(floored.z), 0};
    fractionAndFourthLaneOut = {fraction.x, fraction.y, fraction.z, fourthLaneValue};
}

[[nodiscard]] MagmaCrustScaleOriginUniforms buildScaleOriginUniforms(
    const glm::dvec3& anchorWorldMeters, const engine::surfaceExplorer::MagmaCrustScaleCascadeDescriptor& descriptor,
    std::uint64_t baseSeed) noexcept {
    MagmaCrustScaleOriginUniforms scale{};
    const double cellSizeMeters = descriptor.cellSizeMeters;
    splitWorldPointForLatticePeriod(anchorWorldMeters, cellSizeMeters, scale.baseCellAndReserved,
                                    scale.baseFractionAndCellSizeMeters, static_cast<float>(cellSizeMeters));
    splitWorldPointForLatticePeriod(anchorWorldMeters, cellSizeMeters * 0.64, scale.coarseNoiseCellAndReserved,
                                    scale.coarseNoiseFractionAndInversePeriod,
                                    static_cast<float>(1.0 / (cellSizeMeters * 0.64)));
    splitWorldPointForLatticePeriod(anchorWorldMeters, cellSizeMeters * 0.23, scale.fineNoiseCellAndReserved,
                                    scale.fineNoiseFractionAndInversePeriod,
                                    static_cast<float>(1.0 / (cellSizeMeters * 0.23)));
    splitWorldPointForLatticePeriod(anchorWorldMeters, cellSizeMeters * 0.10, scale.microNoiseCellAndReserved,
                                    scale.microNoiseFractionAndInversePeriod,
                                    static_cast<float>(1.0 / (cellSizeMeters * 0.10)));
    scale.scaleDescriptorParameters = {
        static_cast<float>(descriptor.baseRiftHalfWidthMeters),
        static_cast<float>(descriptor.cyclePeriodSeconds),
        static_cast<float>(descriptor.reliefAmplitudeMeters),
        static_cast<float>(descriptor.minimumVisibleFilterMeters),
    };
    scale.combineWeightsAndReserved = {
        static_cast<float>(descriptor.riftCombineWeight),
        static_cast<float>(descriptor.founderingAndAgeWeight),
        static_cast<float>(descriptor.reliefCombineWeight),
        0.0f,
    };
    const std::uint64_t scaleSeed = baseSeed ^ descriptor.seedSalt;
    scale.scaleSeedLowHighAndReserved = {
        static_cast<std::uint32_t>(scaleSeed & 0xFFFFFFFFULL),
        static_cast<std::uint32_t>(scaleSeed >> 32U),
        0U,
        0U,
    };
    return scale;
}

struct MagmaCrustUniformContext {
    double planetRadiusMeters = 6'371'000.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double elapsedSeconds = 0.0;
    std::uint64_t worldCrustSeed = 0U;
    bool enabled = false;
};

[[nodiscard]] MagmaCrustUniformContext makeMagmaCrustUniformContext(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary, double radiusMeters,
    double fallbackElapsedSeconds) noexcept {
    MagmaCrustUniformContext context{};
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
    if (std::isfinite(fallbackElapsedSeconds) && fallbackElapsedSeconds > 0.0) {
        context.elapsedSeconds = fallbackElapsedSeconds;
    }
    if (localFlow != nullptr && std::isfinite(localFlow->sessionElapsedSeconds) &&
        localFlow->sessionElapsedSeconds > context.elapsedSeconds) {
        context.elapsedSeconds = localFlow->sessionElapsedSeconds;
    }
    const std::uint64_t planetarySeed = engine::surfaceExplorer::derivePlanetaryBasaltCrustSeed(planetary->planetSeed);
    context.worldCrustSeed =
        (localFlow != nullptr && localFlow->worldCrustSeed != 0U) ? localFlow->worldCrustSeed : planetarySeed;
    context.enabled = planetary->hasAuthoritativeMoltenSurface ||
                      (localFlow != nullptr && !localFlow->useUniformAmbientShaderCooling &&
                       localFlow->ambientSkinSolidusKelvin > 0.0);
    return context;
}

} // namespace

MagmaCrustShaderUniforms buildMagmaCrustShaderUniforms(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       double radiusMeters,
                                                       const engine::surfaceExplorer::SurfaceRelief* relief,
                                                       double fallbackElapsedSeconds) noexcept {
    using namespace engine::surfaceExplorer;
    MagmaCrustShaderUniforms uniforms{};
    if (relief == nullptr) {
        return uniforms;
    }
    const PlanetarySurfaceRelief* planetary =
        relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells) ? &*relief->planetaryCells
                                                                                          : nullptr;
    const auto* localFlow = relief->localFlow.get();
    if (localFlow != nullptr && localFlow->useUniformAmbientShaderCooling) {
        return uniforms;
    }
    const MagmaCrustUniformContext crustContext =
        makeMagmaCrustUniformContext(*relief, planetary, radiusMeters, fallbackElapsedSeconds);
    const bool hasMoltenFlow = localFlow != nullptr && localFlow->fluidKind == SurfaceFlowFluidKind::Magma &&
                               localFlow->ambientSkinSolidusKelvin >= minimumSilicateMagmaSolidusKelvin &&
                               localFlow->ambientSkinLiquidusKelvin > localFlow->ambientSkinSolidusKelvin;
    const bool hasMoltenPlanet = planetary != nullptr && planetary->hasAuthoritativeMoltenSurface;
    if (!crustContext.enabled || !(hasMoltenPlanet || hasMoltenFlow)) {
        return uniforms;
    }

    // Always match geometry and static chunk baking radius (crustContext.planetRadiusMeters) so 3D lattice samples
    // align radially with CPU-baked heightfield relief even if a local flow snapshot carries a default radius.
    const double resolvedRadiusMeters = std::max(crustContext.planetRadiusMeters, 10'000.0);
    const glm::dvec2 anchorChart = explorer.chartMeters;
    const glm::dvec3 anchorSurfaceChart = projectSurfaceChart(anchorChart, resolvedRadiusMeters);
    const glm::dvec3 anchorWorldMeters = explorer.east * anchorSurfaceChart.x +
                                         explorer.up * (resolvedRadiusMeters + anchorSurfaceChart.y) +
                                         explorer.south * anchorSurfaceChart.z;
    double solidusKelvin = crustContext.solidusTemperatureKelvin;
    double liquidusKelvin = crustContext.liquidusTemperatureKelvin;
    if (!(solidusKelvin >= minimumSilicateMagmaSolidusKelvin) || !(liquidusKelvin > solidusKelvin)) {
        if (planetary != nullptr) {
            std::uint32_t hint = invalidDelaunayTriangleHint;
            const glm::dvec3 observerDirection = glm::normalize(anchorWorldMeters);
            const SurfaceMaterialSample sample =
                samplePlanetarySurfaceWithHint(*planetary, observerDirection, hint, nullptr, nullptr, nullptr, false,
                                               nullptr, engine::regionalLandscape::mesoscaleFilterWidthEndMeters);
            if (sample.solidusTemperatureKelvin >= static_cast<float>(minimumSilicateMagmaSolidusKelvin) &&
                sample.liquidusTemperatureKelvin > sample.solidusTemperatureKelvin) {
                solidusKelvin = static_cast<double>(sample.solidusTemperatureKelvin);
                liquidusKelvin = static_cast<double>(sample.liquidusTemperatureKelvin);
            }
        }
        if (!(solidusKelvin >= minimumSilicateMagmaSolidusKelvin) || !(liquidusKelvin > solidusKelvin)) {
            solidusKelvin = defaultMagmaCrustSolidusKelvin;
            liquidusKelvin = defaultMagmaCrustLiquidusKelvin;
        }
    }

    const std::uint64_t resolvedSeed =
        crustContext.worldCrustSeed != 0U ? crustContext.worldCrustSeed : 0x4D41474D413031ULL;

    uniforms.stateParameters = {
        1.0f,
        static_cast<float>(std::max(0.0, crustContext.elapsedSeconds)),
        static_cast<float>(solidusKelvin),
        static_cast<float>(liquidusKelvin),
    };
    uniforms.anchorSurfaceChartAndRadius = {
        static_cast<float>(anchorSurfaceChart.x),
        static_cast<float>(anchorSurfaceChart.y),
        static_cast<float>(anchorSurfaceChart.z),
        static_cast<float>(resolvedRadiusMeters),
    };
    uniforms.meltoutBoundsKelvinAndReserved = {
        static_cast<float>(magmaCrustSuperheatedMeltoutStartKelvin),
        static_cast<float>(magmaCrustSuperheatedMeltoutCompleteKelvin),
        0.0f,
        0.0f,
    };
    static_assert(magmaCrustScaleCascadeCount == 4U);
    for (std::size_t scaleIndex = 0U; scaleIndex < magmaCrustScaleCascadeCount; ++scaleIndex) {
        uniforms.scales[scaleIndex] =
            buildScaleOriginUniforms(anchorWorldMeters, magmaCrustScaleCascadeDescriptorAt(scaleIndex), resolvedSeed);
    }
    return uniforms;
}

} // namespace derivean::render::world
