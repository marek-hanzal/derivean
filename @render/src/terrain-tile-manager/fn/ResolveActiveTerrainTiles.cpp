#include "terrain-tile-manager/fn/ResolveActiveTerrainTiles.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/TerrainTileQuadtreeHelpers.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <unordered_map>
#include <vector>

namespace derivean::render::terrainTileManager {
namespace {

[[nodiscard]] TerrainTileGpuSlot* findAtomicallyResidentSlot(TerrainTileGpuArenaState& gpuArenas,
                                                             const TerrainTileKey& key,
                                                             std::uint64_t currentFrameNumber) noexcept {
    const auto iterator = gpuArenas.residentTiles.find(key);
    if (iterator == gpuArenas.residentTiles.end() || !iterator->second.atomicallyResident) {
        return nullptr;
    }
    iterator->second.lastUsedFrame = currentFrameNumber;
    return &iterator->second;
}

[[nodiscard]] TerrainTileGpuSlot* findAtomicallyResidentEitherRepresentation(TerrainTileGpuArenaState& gpuArenas,
                                                                             const TerrainTileKey& preferredKey,
                                                                             std::uint64_t currentFrameNumber) noexcept {
    if (TerrainTileGpuSlot* exact = findAtomicallyResidentSlot(gpuArenas, preferredKey, currentFrameNumber)) {
        return exact;
    }
    TerrainTileKey alternateKey = preferredKey;
    alternateKey.representationKind = detail::alternateRepresentation(preferredKey.representationKind);
    return findAtomicallyResidentSlot(gpuArenas, alternateKey, currentFrameNumber);
}

[[nodiscard]] bool collectResidentDescendantSlotsRecursive(const TerrainTileKey& parentKey, int remainingDepth,
                                                           TerrainTileGpuArenaState& gpuArenas,
                                                           std::uint64_t currentFrameNumber,
                                                           std::vector<TerrainTileGpuSlot*>& resolvedSlotsOut) {
    if (remainingDepth <= 0 || parentKey.edgeMeters < 2 * engine::surfaceExplorer::smallestSurfaceChunkMeters) {
        return false;
    }
    const std::int32_t childEdgeMeters = parentKey.edgeMeters / 2;
    const std::size_t initialCount = resolvedSlotsOut.size();
    for (int southQuadrant = 0; southQuadrant < 2; ++southQuadrant) {
        for (int eastQuadrant = 0; eastQuadrant < 2; ++eastQuadrant) {
            TerrainTileKey childKey = parentKey;
            childKey.westMeters = parentKey.westMeters + eastQuadrant * childEdgeMeters;
            childKey.northMeters = parentKey.northMeters + southQuadrant * childEdgeMeters;
            childKey.edgeMeters = childEdgeMeters;
            if (TerrainTileGpuSlot* residentChild =
                    findAtomicallyResidentEitherRepresentation(gpuArenas, childKey, currentFrameNumber)) {
                resolvedSlotsOut.push_back(residentChild);
            } else if (!collectResidentDescendantSlotsRecursive(childKey, remainingDepth - 1, gpuArenas,
                                                                currentFrameNumber, resolvedSlotsOut)) {
                resolvedSlotsOut.resize(initialCount);
                return false;
            }
        }
    }
    return true;
}

} // namespace

void resolveActiveTerrainDrawBatches(std::span<const DesiredTerrainTile> desiredCameraTiles,
                                     std::span<const DesiredTerrainTile> desiredShadowOnlyTiles,
                                     const world::PlanetSurfaceUniforms& surfaceUniforms,
                                     std::uint64_t currentFrameNumber, TerrainTileGpuArenaState& gpuArenasInOut,
                                     TerrainTileDrawBatches& drawBatchesOut) {
    drawBatchesOut.clear();
    if (desiredCameraTiles.empty() && desiredShadowOnlyTiles.empty()) {
        return;
    }

    std::vector<TerrainTileGpuSlot*> candidateCameraSlots;
    candidateCameraSlots.reserve(desiredCameraTiles.size() * 2U);
    for (const DesiredTerrainTile& desired : desiredCameraTiles) {
        if (TerrainTileGpuSlot* exactSlot = findAtomicallyResidentSlot(gpuArenasInOut, desired.key, currentFrameNumber)) {
            candidateCameraSlots.push_back(exactSlot);
            continue;
        }
        TerrainTileKey alternateKey = desired.key;
        alternateKey.representationKind = detail::alternateRepresentation(desired.key.representationKind);
        if (TerrainTileGpuSlot* alternateSlot =
                findAtomicallyResidentSlot(gpuArenasInOut, alternateKey, currentFrameNumber)) {
            candidateCameraSlots.push_back(alternateSlot);
            continue;
        }
        if (collectResidentDescendantSlotsRecursive(desired.key, maximumFallbackDescendantDepth, gpuArenasInOut,
                                                    currentFrameNumber, candidateCameraSlots)) {
            continue;
        }
        std::int32_t parentEdge = desired.key.edgeMeters;
        for (int level = 0; level < maximumFallbackAncestorLevels && parentEdge < meshletMaximumTileEdgeMeters;
             ++level) {
            parentEdge *= 2;
            TerrainTileKey parentKey = desired.key;
            parentKey.westMeters = detail::snapCoordinateDown(desired.key.westMeters, parentEdge);
            parentKey.northMeters = detail::snapCoordinateDown(desired.key.northMeters, parentEdge);
            parentKey.edgeMeters = parentEdge;
            if (TerrainTileGpuSlot* parentSlot =
                    findAtomicallyResidentEitherRepresentation(gpuArenasInOut, parentKey, currentFrameNumber)) {
                candidateCameraSlots.push_back(parentSlot);
                break;
            }
        }
    }

    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot*, TerrainTileBoundsKeyHash> uniqueSlotsByBounds;
    uniqueSlotsByBounds.reserve(candidateCameraSlots.size() * 2U + 16U);
    TerrainTileBoundsSet allCandidateBounds;
    allCandidateBounds.reserve(candidateCameraSlots.size() * 2U + 16U);
    for (TerrainTileGpuSlot* slot : candidateCameraSlots) {
        const TerrainTileBoundsKey bounds = makeTerrainTileBoundsKey(slot->key);
        if (uniqueSlotsByBounds.emplace(bounds, slot).second) {
            allCandidateBounds.insert(bounds);
        }
    }

    std::vector<const TerrainTileGpuSlot*> finalEmittedCameraTiles;
    finalEmittedCameraTiles.reserve(uniqueSlotsByBounds.size());
    for (const auto& [bounds, slot] : uniqueSlotsByBounds) {
        if (!detail::hasEmittedStrictAncestor(bounds, allCandidateBounds)) {
            finalEmittedCameraTiles.push_back(slot);
        }
    }
    std::sort(finalEmittedCameraTiles.begin(), finalEmittedCameraTiles.end(),
              [](const TerrainTileGpuSlot* left, const TerrainTileGpuSlot* right) noexcept {
                  return left->key < right->key;
              });

    std::array<glm::vec4, 6U> cameraPlanes{};
    const std::size_t cameraPlaneCount =
        world::extractVolumetricClipFrustumPlanes(surfaceUniforms.viewProjection, true, cameraPlanes);
    const glm::vec3 eyeMeters(surfaceUniforms.eyeMetersAndRadius);
    TerrainTileKeySet emittedShadowKeys;
    emittedShadowKeys.reserve(finalEmittedCameraTiles.size() + desiredShadowOnlyTiles.size() + 16U);

    for (const TerrainTileGpuSlot* slot : finalEmittedCameraTiles) {
        ++drawBatchesOut.activeTileCount;
        if (slot->volumetricSolidSlot.resident) {
            ++drawBatchesOut.activeVolumetricTileCount;
            const bool recordForShadows = emittedShadowKeys.insert(slot->key).second;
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
                }
            }
        } else if (slot->meshletSolidSlot.resident && slot->meshletSolidSlot.triangleIndexCount >= 3U) {
            ++drawBatchesOut.activeMeshletTileCount;
            drawBatchesOut.meshletBatches.push_back(TerrainTileDrawBatches::MeshletDrawBatch{
                slot->meshletSolidSlot.firstVertex, slot->meshletSolidSlot.firstIndex,
                slot->meshletSolidSlot.triangleIndexCount, slot->meshletSolidSlot.shellBlockIndex,
                slot->minimumCurvedMeters, slot->maximumCurvedMeters, slot->hasCurvedBounds});
        }
    }

    for (const DesiredTerrainTile& shadowDesired : desiredShadowOnlyTiles) {
        TerrainTileGpuSlot* shadowSlot =
            findAtomicallyResidentSlot(gpuArenasInOut, shadowDesired.key, currentFrameNumber);
        if (shadowSlot == nullptr || !shadowSlot->volumetricSolidSlot.resident ||
            !emittedShadowKeys.insert(shadowSlot->key).second) {
            continue;
        }
        for (const VolumetricSolidSubDraw& subDraw : shadowSlot->volumetricSolidSlot.subDraws) {
            drawBatchesOut.shadowVolumetricBatches.push_back(TerrainTileDrawBatches::VolumetricDrawBatch{
                shadowSlot->volumetricSolidSlot.firstVertex + subDraw.localFirstVertex,
                shadowSlot->volumetricSolidSlot.firstIndex + subDraw.localFirstIndex, subDraw.triangleIndexCount,
                subDraw.minimumCurvedMeters, subDraw.maximumCurvedMeters});
        }
    }

    detail::buildDynamicStitchedFluidBatches(finalEmittedCameraTiles, archetypeFluid::ArchetypeFluidPassKind::Opaque,
                                             gpuArenasInOut.staticFluidIndexState.variantRanges,
                                             drawBatchesOut.opaqueFluidBatches);
    detail::buildDynamicStitchedFluidBatches(finalEmittedCameraTiles,
                                             archetypeFluid::ArchetypeFluidPassKind::Translucent,
                                             gpuArenasInOut.staticFluidIndexState.variantRanges,
                                             drawBatchesOut.translucentFluidBatches);
    drawBatchesOut.activeFluidTileCount =
        drawBatchesOut.opaqueFluidBatches.size() + drawBatchesOut.translucentFluidBatches.size();
}

} // namespace derivean::render::terrainTileManager
