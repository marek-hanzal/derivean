#include "terrain-tile-manager/fn/ResolveActiveTerrainTiles.hpp"

#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/TerrainTileQuadtreeHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <unordered_map>
#include <vector>

namespace derivean::render::terrainTileManager {

void resolveActiveTerrainDrawBatches(std::span<const DesiredTerrainTile> desiredCameraTiles,
                                     std::span<const DesiredTerrainTile> desiredShadowOnlyTiles,
                                     const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                     const world::PlanetSurfaceUniforms& surfaceUniforms,
                                     std::uint64_t currentFrameNumber, TerrainTileGpuArenaState& gpuArenasInOut,
                                     TerrainTileDrawBatches& drawBatchesOut) {
    drawBatchesOut.clear();
    drawBatchesOut.observerChartMeters = {static_cast<float>(explorer.chartMeters.x),
                                          static_cast<float>(explorer.chartMeters.y)};
    drawBatchesOut.observerAltitudeMeters = (std::isfinite(explorer.altitudeMeters) && explorer.altitudeMeters > 0.0)
                                                ? static_cast<float>(explorer.altitudeMeters)
                                                : 0.0f;
    if (desiredCameraTiles.empty() && desiredShadowOnlyTiles.empty()) {
        return;
    }

    auto& scratch = drawBatchesOut.resolveScratch;
    std::vector<TerrainTileGpuSlot*>& candidateCameraSlots = scratch.candidateCameraSlots;
    candidateCameraSlots.reserve(desiredCameraTiles.size() * 2U);
    for (const DesiredTerrainTile& desired : desiredCameraTiles) {
        if (TerrainTileGpuSlot* exactSlot =
                detail::findAtomicallyResidentSlot(gpuArenasInOut, desired.boundsKey, currentFrameNumber)) {
            candidateCameraSlots.push_back(exactSlot);
            continue;
        }
        if (detail::collectResidentDescendantSlotsRecursive(desired.boundsKey, maximumFallbackDescendantDepth,
                                                            gpuArenasInOut, currentFrameNumber, candidateCameraSlots)) {
            continue;
        }
        std::int32_t parentEdge = desired.boundsKey.edgeMeters;
        for (int level = 0; level < maximumFallbackAncestorLevels && parentEdge < cdlodMaximumTileEdgeMeters; ++level) {
            parentEdge *= 2;
            const TerrainTileBoundsKey parentBounds{
                .westMeters = detail::snapCoordinateDown(desired.boundsKey.westMeters, parentEdge),
                .northMeters = detail::snapCoordinateDown(desired.boundsKey.northMeters, parentEdge),
                .edgeMeters = parentEdge,
            };
            if (TerrainTileGpuSlot* parentSlot =
                    detail::findAtomicallyResidentSlot(gpuArenasInOut, parentBounds, currentFrameNumber)) {
                candidateCameraSlots.push_back(parentSlot);
                break;
            }
        }
    }

    auto& uniqueSlotsByBounds = scratch.uniqueSlotsByBounds;
    if (uniqueSlotsByBounds.bucket_count() < candidateCameraSlots.size() * 2U + 16U) {
        uniqueSlotsByBounds.reserve(candidateCameraSlots.size() * 2U + 16U);
    }
    TerrainTileBoundsSet& allCandidateBounds = scratch.allCandidateBounds;
    if (allCandidateBounds.bucket_count() < candidateCameraSlots.size() * 2U + 16U) {
        allCandidateBounds.reserve(candidateCameraSlots.size() * 2U + 16U);
    }
    for (TerrainTileGpuSlot* slot : candidateCameraSlots) {
        if (uniqueSlotsByBounds.emplace(slot->boundsKey, slot).second) {
            allCandidateBounds.insert(slot->boundsKey);
        }
    }

    std::vector<const TerrainTileGpuSlot*>& finalEmittedCameraTiles = scratch.finalEmittedCameraTiles;
    finalEmittedCameraTiles.reserve(uniqueSlotsByBounds.size());
    TerrainTileBoundsSet& emittedCameraBoundsSet = scratch.emittedCameraBoundsSet;
    if (emittedCameraBoundsSet.bucket_count() < uniqueSlotsByBounds.size() * 2U + 16U) {
        emittedCameraBoundsSet.reserve(uniqueSlotsByBounds.size() * 2U + 16U);
    }
    for (const auto& [bounds, slot] : uniqueSlotsByBounds) {
        if (!detail::hasEmittedStrictAncestor(bounds, allCandidateBounds)) {
            finalEmittedCameraTiles.push_back(slot);
            emittedCameraBoundsSet.insert(bounds);
        }
    }
    const auto computeSquaredCameraDistance = [&](const TerrainTileBoundsKey& key) noexcept {
        const double minimumEast = static_cast<double>(key.westMeters);
        const double maximumEast = minimumEast + static_cast<double>(key.edgeMeters);
        const double minimumSouth = static_cast<double>(key.northMeters);
        const double maximumSouth = minimumSouth + static_cast<double>(key.edgeMeters);
        const double deltaEast =
            std::max({minimumEast - explorer.chartMeters.x, 0.0, explorer.chartMeters.x - maximumEast});
        const double deltaSouth =
            std::max({minimumSouth - explorer.chartMeters.y, 0.0, explorer.chartMeters.y - maximumSouth});
        return deltaEast * deltaEast + deltaSouth * deltaSouth;
    };
    // Sort front-to-back by camera distance to maximize Early-Z and TBDR Hidden Surface Removal.
    std::sort(finalEmittedCameraTiles.begin(), finalEmittedCameraTiles.end(),
              [&](const TerrainTileGpuSlot* left, const TerrainTileGpuSlot* right) noexcept {
                  const double leftDistanceSquared = computeSquaredCameraDistance(left->boundsKey);
                  const double rightDistanceSquared = computeSquaredCameraDistance(right->boundsKey);
                  if (leftDistanceSquared != rightDistanceSquared) {
                      return leftDistanceSquared < rightDistanceSquared;
                  }
                  return left->boundsKey < right->boundsKey;
              });

    std::array<glm::vec4, 6U> cameraPlanes{};
    const std::size_t cameraPlaneCount =
        world::extractVolumetricClipFrustumPlanes(surfaceUniforms.viewProjection, true, cameraPlanes);
    const glm::vec3 eyeMeters(surfaceUniforms.eyeMetersAndRadius);
    TerrainTileBoundsSet& emittedShadowBounds = scratch.emittedShadowBounds;
    if (emittedShadowBounds.bucket_count() < finalEmittedCameraTiles.size() + desiredShadowOnlyTiles.size() + 16U) {
        emittedShadowBounds.reserve(finalEmittedCameraTiles.size() + desiredShadowOnlyTiles.size() + 16U);
    }

    constexpr double maximumShadowCasterDistanceSquared =
        cdlodFarShadowCasterCutoffRadiusMeters * cdlodFarShadowCasterCutoffRadiusMeters;
    for (const TerrainTileGpuSlot* slot : finalEmittedCameraTiles) {
        ++drawBatchesOut.activeTileCount;
        if (slot->cdlodSolidSlot.resident) {
            const std::uint8_t coarseEdgesMask =
                detail::computeDynamicCoarseEdgesMask(slot->boundsKey, emittedCameraBoundsSet);
            const auto& range = gpuArenasInOut.staticCdlodIndexState.variantRanges[coarseEdgesMask & 0x0FU];
            if (range.indexCount >= 3U) {
                ++drawBatchesOut.activeCdlodTileCount;
                const auto batch = detail::makeCdlodDrawBatch(*slot, range);
                if (slot->boundsKey.edgeMeters <= cdlodShadowCasterMaximumEdgeMeters &&
                    computeSquaredCameraDistance(slot->boundsKey) <= maximumShadowCasterDistanceSquared &&
                    emittedShadowBounds.insert(slot->boundsKey).second) {
                    drawBatchesOut.shadowCdlodBatches.push_back(batch);
                }
                if (!slot->hasCurvedBounds ||
                    world::isVolumetricCurvedBoxVisibleInFrustum(slot->minimumCurvedMeters, slot->maximumCurvedMeters,
                                                                 eyeMeters, cameraPlanes, cameraPlaneCount)) {
                    drawBatchesOut.cameraCdlodBatches.push_back(batch);
                    drawBatchesOut.activeTriangleCount += static_cast<std::size_t>(range.indexCount) / 3U;
                    ++drawBatchesOut.activeDrawCallCount;
                    detail::appendResidentTileArchetypeInstancesIfWithinRange(
                        slot->boundsKey, explorer.chartMeters,
                        archetypeInstances::archetypeInstanceRockFadeEndDistanceMeters, gpuArenasInOut,
                        drawBatchesOut.cameraArchetypeInstanceTiles);
                }
            }
        } else if (slot->volumetricSolidSlot.resident) {
            ++drawBatchesOut.activeVolumetricTileCount;
            const bool recordForShadows = emittedShadowBounds.insert(slot->boundsKey).second;
            bool anyVolumetricSubDrawVisible = false;
            for (const VolumetricSolidSubDraw& subDraw : slot->volumetricSolidSlot.subDraws) {
                const TerrainTileDrawBatches::VolumetricDrawBatch batch{
                    slot->volumetricSolidSlot.firstVertex + subDraw.localFirstVertex,
                    slot->volumetricSolidSlot.firstIndex + subDraw.localFirstIndex, subDraw.triangleIndexCount,
                    subDraw.minimumCurvedMeters, subDraw.maximumCurvedMeters};
                if (recordForShadows) {
                    drawBatchesOut.shadowVolumetricBatches.push_back(batch);
                }
                if (world::isVolumetricCurvedBoxVisibleInFrustum(subDraw.minimumCurvedMeters,
                                                                 subDraw.maximumCurvedMeters, eyeMeters, cameraPlanes,
                                                                 cameraPlaneCount)) {
                    drawBatchesOut.cameraVolumetricBatches.push_back(batch);
                    drawBatchesOut.activeTriangleCount += static_cast<std::size_t>(subDraw.triangleIndexCount) / 3U;
                    ++drawBatchesOut.activeDrawCallCount;
                    anyVolumetricSubDrawVisible = true;
                }
            }
            if (anyVolumetricSubDrawVisible) {
                detail::appendResidentTileArchetypeInstancesIfWithinRange(
                    slot->boundsKey, explorer.chartMeters,
                    archetypeInstances::archetypeInstanceRockFadeEndDistanceMeters, gpuArenasInOut,
                    drawBatchesOut.cameraArchetypeInstanceTiles);
            }
        }
    }

    for (const DesiredTerrainTile& shadowDesired : desiredShadowOnlyTiles) {
        TerrainTileGpuSlot* shadowSlot =
            detail::findAtomicallyResidentSlot(gpuArenasInOut, shadowDesired.boundsKey, currentFrameNumber);
        if (shadowSlot == nullptr || !emittedShadowBounds.insert(shadowSlot->boundsKey).second) {
            continue;
        }
        if (shadowSlot->cdlodSolidSlot.resident) {
            const auto& range = gpuArenasInOut.staticCdlodIndexState.variantRanges[0U];
            if (range.indexCount >= 3U) {
                drawBatchesOut.shadowCdlodBatches.push_back(detail::makeCdlodDrawBatch(*shadowSlot, range));
            }
        } else if (shadowSlot->volumetricSolidSlot.resident) {
            for (const VolumetricSolidSubDraw& subDraw : shadowSlot->volumetricSolidSlot.subDraws) {
                drawBatchesOut.shadowVolumetricBatches.push_back(TerrainTileDrawBatches::VolumetricDrawBatch{
                    shadowSlot->volumetricSolidSlot.firstVertex + subDraw.localFirstVertex,
                    shadowSlot->volumetricSolidSlot.firstIndex + subDraw.localFirstIndex, subDraw.triangleIndexCount,
                    subDraw.minimumCurvedMeters, subDraw.maximumCurvedMeters});
            }
        }
        detail::appendResidentTileArchetypeInstancesIfWithinRange(
            shadowSlot->boundsKey, explorer.chartMeters,
            archetypeInstances::archetypeInstanceShadowOnlyGatherRadiusMeters, gpuArenasInOut,
            drawBatchesOut.shadowOnlyArchetypeInstanceTiles);
    }

    detail::buildDynamicStitchedFluidBatches(finalEmittedCameraTiles, archetypeFluid::ArchetypeFluidPassKind::Opaque,
                                             gpuArenasInOut.staticFluidIndexState.variantRanges,
                                             scratch.fluidBoundsScratch, scratch.fluidMatchingSlotsScratch,
                                             drawBatchesOut.opaqueFluidBatches);
    detail::buildDynamicStitchedFluidBatches(
        finalEmittedCameraTiles, archetypeFluid::ArchetypeFluidPassKind::Translucent,
        gpuArenasInOut.staticFluidIndexState.variantRanges, scratch.fluidBoundsScratch,
        scratch.fluidMatchingSlotsScratch, drawBatchesOut.translucentFluidBatches);
    drawBatchesOut.activeFluidTileCount =
        drawBatchesOut.opaqueFluidBatches.size() + drawBatchesOut.translucentFluidBatches.size();
    for (const auto* fluidList : {&drawBatchesOut.opaqueFluidBatches, &drawBatchesOut.translucentFluidBatches}) {
        for (const auto& fluidBatch : *fluidList) {
            drawBatchesOut.activeTriangleCount += static_cast<std::size_t>(fluidBatch.indexCount) / 3U;
            ++drawBatchesOut.activeDrawCallCount;
        }
    }
}

} // namespace derivean::render::terrainTileManager
