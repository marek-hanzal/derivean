#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

} // namespace

void bakePlanetarySurfaceChunk(CachedSurfaceChunkGeometry& output, const SurfaceChunkSampling& sampling,
                               const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
                               const SurfaceExplorer& explorer, double radiusMeters, bool ignoreLocalFlow) {
    const auto& [chunk, hintSeed, uniformCell, uniformOceanDecomposition] = sampling;
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 origin(chunk.x, chunk.y);
    const double borderPaddingMeters = 2.0 * spacingMeters;
    const bool touchesLocalFlow =
        !ignoreLocalFlow && relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters,
                                           origin - glm::dvec2{borderPaddingMeters},
                                           origin + glm::dvec2{static_cast<double>(chunk.z) + borderPaddingMeters});
    const bool touchesLiveBolideCraters =
        relief.liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) &&
        engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(
            *relief.liveBolideCraters, explorer, radiusMeters, origin - glm::dvec2{borderPaddingMeters},
            origin + glm::dvec2{static_cast<double>(chunk.z) + borderPaddingMeters});
    const bool touchesLiveSeismicEdits =
        relief.liveSeismicEdits && engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()) &&
        engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
            *relief.liveSeismicEdits, explorer, radiusMeters, origin - glm::dvec2{borderPaddingMeters},
            origin + glm::dvec2{static_cast<double>(chunk.z) + borderPaddingMeters});
    const ChunkMagmaCrustContext magmaCrustContext = makeChunkMagmaCrustContext(relief, &planetary, radiusMeters);
    SurfaceRelief filteredRelief{};
    const SurfaceRelief* activeRelief = &relief;
    if (ignoreLocalFlow && relief.localFlow != nullptr && (touchesLiveBolideCraters || touchesLiveSeismicEdits)) {
        filteredRelief = relief;
        filteredRelief.localFlow.reset();
        activeRelief = &filteredRelief;
    }
    const bool usesReliefOverlay = touchesLocalFlow || touchesLiveBolideCraters || touchesLiveSeismicEdits;

    // Every chunk from 4 m to horizon renders through the unified continuous 3D heightfield pipeline, with Pass 2
    // translucent water overlays emitted for ice-free water chunks <= 32 m.
    const bool worldHasLiquidWater =
        planetary.hasAuthoritativeSurfaceWater ||
        (activeRelief->localFlow && activeRelief->localFlow->fluidKind == SurfaceFlowFluidKind::Water);
    const bool separateTranslucentWater = worldHasLiquidWater && (chunk.z <= maximumTranslucentWaterChunkMeters);
    if (uniformCell && !(separateTranslucentWater && uniformOceanDecomposition.hasWater)) {
        bakeUniformSurfaceChunk(output, chunk, *uniformCell);
        output.bakedWithMagmaCrust = false;
        output.bakedMagmaCrustEpoch = 0U;
        updateEstimatedSurfaceChunkBytes(output);
        return;
    }

    bakeContinuousHeightfieldChunk(output, chunk, hintSeed, *activeRelief, planetary, explorer, radiusMeters,
                                   usesReliefOverlay, &magmaCrustContext, separateTranslucentWater);
}

} // namespace derivean::render::world
