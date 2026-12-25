#include "surface-clipmap/fn/BakeSurfaceClipmapRegions.hpp"

#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/PrepareRenderRegionImpactCraters.hpp"
#include "surface-chunk-cache/fn/RunParallelChunkRange.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <vector>

namespace derivean::render::world {
namespace {

constexpr std::size_t channelsPerTexel = 4U;

struct ClipmapTileJob {
    std::size_t taskIndex = 0U;
    std::uint32_t offsetX = 0U;
    std::uint32_t offsetY = 0U;
    std::uint32_t widthTexels = 0U;
    std::uint32_t heightTexels = 0U;
};

void refreshRingEmissionFlags(std::span<const SurfaceClipmapGridRegionTask> tasks,
                              std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings) noexcept {
    for (std::uint32_t ringIndex = 0U; ringIndex < surfaceClipmapRingCount; ++ringIndex) {
        bool ringUpdated = false;
        for (const SurfaceClipmapGridRegionTask& task : tasks) {
            if (task.ringIndex == ringIndex) {
                ringUpdated = true;
                break;
            }
        }
        if (!ringUpdated) {
            continue;
        }
        const auto& texels = rings[ringIndex].texelsHalfFloat;
        rings[ringIndex].hasEmission = false;
        for (std::size_t index = 0U; index < texels.size(); index += channelsPerTexel) {
            if (texels[index + 1U] != 0U || texels[index + 2U] != 0U || texels[index + 3U] != 0U) {
                rings[ringIndex].hasEmission = true;
                break;
            }
        }
    }
}

// Conservative per-tile rock-formation gate on Ring 0 and Ring 1 only: returns false in ~5 ns outside active provinces
// via SingleDelaunayTriangleRegion so inactive regions incur zero per-texel SDF evaluation cost.
[[nodiscard]] bool clipmapTileMayHaveRockFormations(
    std::uint32_t ringIndex, const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 minimumChartMeters,
    glm::dvec2 maximumChartMeters, std::uint32_t& hintTriangleIndex,
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* activeSingleTriangle) noexcept {
    using namespace engine::surfaceRockFormations;
    if (ringIndex > 1U || planetary == nullptr || !planetary->processFields.valid ||
        !planetary->processFields.hasActiveMultiscaleLandforms || !(radiusMeters > 0.0)) {
        return false;
    }
    if (activeSingleTriangle != nullptr &&
        !triangleMayActivateRockFormations(*planetary, activeSingleTriangle->vertexCellIndices)) {
        return false;
    }
    if (ringIndex == 0U) {
        const int minimumTileX = static_cast<int>(std::floor(minimumChartMeters.x / rockFormationTileSizeMeters));
        const int maximumTileX =
            static_cast<int>(std::floor((maximumChartMeters.x - 1.0e-6) / rockFormationTileSizeMeters));
        const int minimumTileZ = static_cast<int>(std::floor(minimumChartMeters.y / rockFormationTileSizeMeters));
        const int maximumTileZ =
            static_cast<int>(std::floor((maximumChartMeters.y - 1.0e-6) / rockFormationTileSizeMeters));
        for (int tileZ = minimumTileZ; tileZ <= maximumTileZ; ++tileZ) {
            for (int tileX = minimumTileX; tileX <= maximumTileX; ++tileX) {
                const glm::dvec2 tileOrigin{static_cast<double>(tileX) * rockFormationTileSizeMeters,
                                            static_cast<double>(tileZ) * rockFormationTileSizeMeters};
                if (doesRockFormationTileActivate(explorer, *planetary, radiusMeters, tileOrigin, &hintTriangleIndex,
                                                  activeSingleTriangle)) {
                    return true;
                }
            }
        }
        return false;
    }
    for (int sampleZ = 0; sampleZ < 3; ++sampleZ) {
        const double chartZ =
            minimumChartMeters.y + 0.5 * static_cast<double>(sampleZ) * (maximumChartMeters.y - minimumChartMeters.y);
        const double originZ = std::floor(chartZ / rockFormationTileSizeMeters) * rockFormationTileSizeMeters;
        for (int sampleX = 0; sampleX < 3; ++sampleX) {
            const double chartX = minimumChartMeters.x +
                                  0.5 * static_cast<double>(sampleX) * (maximumChartMeters.x - minimumChartMeters.x);
            const double originX = std::floor(chartX / rockFormationTileSizeMeters) * rockFormationTileSizeMeters;
            if (doesRockFormationTileActivate(explorer, *planetary, radiusMeters, {originX, originZ},
                                              &hintTriangleIndex, activeSingleTriangle)) {
                return true;
            }
        }
    }
    return false;
}

} // namespace

void bakeSurfaceClipmapGridRegions(std::span<const SurfaceClipmapGridRegionTask> tasks,
                                   std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings,
                                   const engine::surfaceExplorer::SurfaceRelief* relief,
                                   const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                   const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeFlow,
                                   const engine::surfaceBolides::LiveBolideCraterLedger* activeLiveBolides,
                                   const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                   core::WorkQueue* workQueue) {
    // Emit heaviest rings first (Ring 3 -> Ring 2 -> Ring 1 -> Ring 0) and distribute tiles with 1-tile dynamic
    // work-stealing so slow outer-ring tiles never clump onto a single worker thread at the tail.
    constexpr std::array<std::uint32_t, surfaceClipmapRingCount> tileEdgeTexelsByRing{16U, 16U, 8U, 8U};
    std::vector<ClipmapTileJob> tileJobs;
    for (std::uint32_t ringCursor = surfaceClipmapRingCount; ringCursor > 0U; --ringCursor) {
        const std::uint32_t targetRingIndex = ringCursor - 1U;
        for (std::size_t taskIndex = 0U; taskIndex < tasks.size(); ++taskIndex) {
            const SurfaceClipmapGridRegionTask& task = tasks[taskIndex];
            if (task.ringIndex != targetRingIndex) {
                continue;
            }
            const std::uint32_t tileEdge = tileEdgeTexelsByRing[task.ringIndex];
            for (std::uint32_t offsetY = 0U; offsetY < task.heightTexels; offsetY += tileEdge) {
                const std::uint32_t tileHeight = std::min(tileEdge, task.heightTexels - offsetY);
                for (std::uint32_t offsetX = 0U; offsetX < task.widthTexels; offsetX += tileEdge) {
                    const std::uint32_t tileWidth = std::min(tileEdge, task.widthTexels - offsetX);
                    tileJobs.push_back({taskIndex, offsetX, offsetY, tileWidth, tileHeight});
                }
            }
        }
    }

    const auto evaluateTileJob = [&](std::size_t jobIndex) noexcept {
        thread_local std::uint32_t hintTriangleIndex = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
        const ClipmapTileJob& job = tileJobs[jobIndex];
        const SurfaceClipmapGridRegionTask& task = tasks[job.taskIndex];
        auto& ring = rings[task.ringIndex];
        const double spacingMeters = surfaceClipmapTexelSpacingsMeters[task.ringIndex];
        const std::int64_t tileStartGridX = task.startGridX + static_cast<std::int64_t>(job.offsetX);
        const std::int64_t tileStartGridY = task.startGridY + static_cast<std::int64_t>(job.offsetY);
        const glm::dvec2 minimumChartMeters{static_cast<double>(tileStartGridX) * spacingMeters,
                                            static_cast<double>(tileStartGridY) * spacingMeters};
        const glm::dvec2 maximumChartMeters{
            static_cast<double>(tileStartGridX + static_cast<std::int64_t>(job.widthTexels)) * spacingMeters,
            static_cast<double>(tileStartGridY + static_cast<std::int64_t>(job.heightTexels)) * spacingMeters};
        regionalImpactCraters.valid = false;
        engine::surfaceExplorer::SingleDelaunayTriangleRegion singleTriangleRegion{};
        if (planetary != nullptr) {
            const std::size_t tileSampleCount =
                static_cast<std::size_t>(job.widthTexels) * static_cast<std::size_t>(job.heightTexels);
            prepareRenderChartRegionImpactCraters(*planetary, explorer, radiusMeters, minimumChartMeters,
                                                  maximumChartMeters, spacingMeters, tileSampleCount,
                                                  regionalImpactCraters, &hintTriangleIndex, &singleTriangleRegion);
        }
        const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
            regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
        const engine::surfaceExplorer::SingleDelaunayTriangleRegion* activeSingleTriangle =
            singleTriangleRegion.valid ? &singleTriangleRegion : nullptr;
        const bool tileOverlapsLiveBolides =
            activeLiveBolides != nullptr &&
            engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(*activeLiveBolides, explorer, radiusMeters,
                                                                        minimumChartMeters, maximumChartMeters, false);
        const bool tileMayHaveRockFormations =
            clipmapTileMayHaveRockFormations(task.ringIndex, planetary, explorer, radiusMeters, minimumChartMeters,
                                             maximumChartMeters, hintTriangleIndex, activeSingleTriangle);

        for (std::uint32_t localY = 0U; localY < job.heightTexels; ++localY) {
            const std::int64_t gridY = tileStartGridY + static_cast<std::int64_t>(localY);
            const std::uint32_t texelY = static_cast<std::uint32_t>(gridY) & surfaceClipmapResolutionMask;
            const double chartSouthMeters = (static_cast<double>(gridY) + 0.5) * spacingMeters;
            std::uint16_t* rowPointer = ring.texelsHalfFloat.data() +
                                        static_cast<std::size_t>(texelY) * surfaceClipmapResolution * channelsPerTexel;
            std::uint8_t* albedoRowPointer = ring.albedoRgba8.data() + static_cast<std::size_t>(texelY) *
                                                                           surfaceClipmapResolution * channelsPerTexel;

            for (std::uint32_t localX = 0U; localX < job.widthTexels; ++localX) {
                const std::int64_t gridX = tileStartGridX + static_cast<std::int64_t>(localX);
                const std::uint32_t texelX = static_cast<std::uint32_t>(gridX) & surfaceClipmapResolutionMask;
                const double chartEastMeters = (static_cast<double>(gridX) + 0.5) * spacingMeters;
                const std::size_t texelOffset = static_cast<std::size_t>(texelX) * channelsPerTexel;
                sampleSurfaceClipmapTexel(relief, planetary, activeFlow, task.sampleActiveFlow, explorer, radiusMeters,
                                          {chartEastMeters, chartSouthMeters}, ring.baseElevationMeters,
                                          hintTriangleIndex, rowPointer + texelOffset, albedoRowPointer + texelOffset,
                                          activeRegionalCraters, activeSingleTriangle, tileOverlapsLiveBolides,
                                          spacingMeters, tileMayHaveRockFormations);
            }
        }
    };

    runDynamicWorkStealingWorkers(tileJobs.size(), workQueue, 2U, [&](const auto& claimNextJob) {
        for (;;) {
            const std::size_t jobIndex = claimNextJob();
            if (jobIndex >= tileJobs.size()) {
                return;
            }
            evaluateTileJob(jobIndex);
        }
    });

    refreshRingEmissionFlags(tasks, rings);
}

} // namespace derivean::render::world
