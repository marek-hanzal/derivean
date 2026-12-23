#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/fn/MergeSimpleSurfaceWalls.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Splits an exposed vertical wall span [bottomLayer, topLayer] along the rock column's authoritative 4-layer
// stratigraphic contacts ([0]=Surface Cap, [1]=Upper Crust, [2]=Lower Crust, [3]=Basement), collapsing adjacent
// sub-spans whose packed matte diffuse albedos are identical so zero redundant wall quads are emitted.
template <typename Callback>
inline void forEachStratigraphicWallBand(const SampledSurfaceCell& rockCell, std::int32_t bottomLayer,
                                         std::int32_t topLayer, Callback&& emitBand) {
    if (bottomLayer >= topLayer) {
        return;
    }
    if (!rockCell.stratigraphy.active) {
        emitBand(bottomLayer, topLayer, readSurfaceCellPackedAlbedo(rockCell));
        return;
    }

    const auto& contacts = rockCell.stratigraphy.contactLayers;
    const auto& bandAlbedos = rockCell.stratigraphy.packedBandAlbedos;
    // Descending layer bounds for the 4 geological strata from top (cap) to bottom (basement):
    // Band 0 (Surface Cap): [contacts[0], +inf)
    // Band 1 (Upper Crust): [contacts[1], contacts[0]]
    // Band 2 (Lower Crust): [contacts[2], contacts[1]]
    // Band 3 (Basement):    (-inf, contacts[2]]
    const std::array<std::int32_t, 4U> bandLowers{contacts[0], contacts[1], contacts[2], bottomLayer};
    const std::array<std::int32_t, 4U> bandUppers{topLayer, contacts[0], contacts[1], contacts[2]};

    bool hasPending = false;
    std::int32_t pendingBottom = bottomLayer;
    std::int32_t pendingTop = bottomLayer;
    float pendingAlbedo = 0.0f;

    // Traverse from deepest (band 3) upward to shallowest (band 0) so consecutive spans connect monotonically.
    for (std::size_t reverseStep = 0U; reverseStep < 4U; ++reverseStep) {
        const std::size_t bandIndex = 3U - reverseStep;
        const std::int32_t clippedBottom = std::max(bottomLayer, bandLowers[bandIndex]);
        const std::int32_t clippedTop = std::min(topLayer, bandUppers[bandIndex]);
        if (clippedBottom >= clippedTop) {
            continue;
        }
        const float bandAlbedo = bandAlbedos[bandIndex];
        if (hasPending && pendingTop == clippedBottom && bandAlbedo == pendingAlbedo) {
            pendingTop = clippedTop;
            continue;
        }
        if (hasPending) {
            emitBand(pendingBottom, pendingTop, pendingAlbedo);
        }
        pendingBottom = clippedBottom;
        pendingTop = clippedTop;
        pendingAlbedo = bandAlbedo;
        hasPending = true;
    }

    if (hasPending) {
        emitBand(pendingBottom, pendingTop, pendingAlbedo);
    }
}

struct ExposedWallSpan {
    std::int32_t bottomLayer = 0;
    std::int32_t topLayer = 0;
    float packedMatteAlbedo = 0.0f;
    bool insideOverhangCavity = false;
};

template <typename Callback>
inline void forEachExposedStratigraphicSpan(const SampledSurfaceCell& rock, const SampledSurfaceCell& neighbor,
                                            Callback&& callback,
                                            const SurfaceChunkContinuousGrid* continuousGrid = nullptr,
                                            glm::ivec2 firstVertex = {}, glm::ivec2 secondVertex = {}) {
    const bool rockPureWater = isSurfaceCellPureLiquidWater(rock);
    const bool neighborPureWater = isSurfaceCellPureLiquidWater(neighbor);
    if (rockPureWater && neighborPureWater) {
        return;
    }
    const bool extendAgainstWater =
        !rockPureWater && neighborPureWater && rock.column.topLayer >= neighbor.column.topLayer;
    const std::int32_t extendedBottomLayer =
        extendAgainstWater
            ? computeWaterBoundaryBottomLayer(neighbor.column.topLayer, continuousGrid, firstVertex, secondVertex)
            : neighbor.column.topLayer;
    if (rock.column == neighbor.column) {
        if (extendAgainstWater) {
            forEachStratigraphicWallBand(rock, extendedBottomLayer, rock.column.topLayer,
                                         [&](std::int32_t bandBottom, std::int32_t bandTop, float bandAlbedo) {
                                             callback(ExposedWallSpan{bandBottom, bandTop, bandAlbedo, false});
                                         });
        }
        return;
    }
    engine::surfaceExplorer::forEachExposedSurfaceWall(
        rock.column, neighbor.column, [&](std::int32_t bottom, std::int32_t top) {
            const bool cavity = engine::surfaceExplorer::hasSurfaceGap(neighbor.column) &&
                                bottom >= neighbor.column.floorLayer && top <= neighbor.column.ceilingLayer;
            const std::int32_t resolvedBottom =
                (extendAgainstWater && !cavity && bottom == neighbor.column.topLayer) ? extendedBottomLayer : bottom;
            forEachStratigraphicWallBand(rock, resolvedBottom, top,
                                         [&](std::int32_t bandBottom, std::int32_t bandTop, float bandAlbedo) {
                                             callback(ExposedWallSpan{bandBottom, bandTop, bandAlbedo, cavity});
                                         });
        });
}

} // namespace derivean::render::world
