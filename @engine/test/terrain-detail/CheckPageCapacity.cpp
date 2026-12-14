#include "CheckPageCapacity.hpp"
#include "TerrainControls.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include <algorithm>
#include <cstdio>
#include <map>

namespace derivean::engine::test::terrainChecks {
namespace {
using voxelGrid::VoxelIndex;
constexpr auto pageSide = 2 * terrainDetail::surfaceEdgeVoxels;
static_assert(pageSide == 64);

VoxelIndex pageOf(VoxelIndex lower) {
    const auto anchor = [](auto index) {
        return index - (index % pageSide + pageSide) % pageSide;
    };
    return {anchor(lower.coordinateX), anchor(lower.coordinateY), anchor(lower.coordinateZ)};
}

// Each isolated plane contributes one owner, at most eight in a 2×2×2 page.
// Exercise the high texture bits as well as both ends of all signed global axes.
void checkWord(VoxelIndex page, const terrainDetail::SurfaceTile& tile) {
    const auto lower = tile.box.lower;
    const auto column = static_cast<unsigned>(lower.coordinateX - page.coordinateX);
    const auto row = static_cast<unsigned>(lower.coordinateY - page.coordinateY);
    const auto layer = static_cast<unsigned>(lower.coordinateZ - page.coordinateZ);
    const auto slot = 2047U - (column / 32 + row / 16 + layer / 8);
    for (const auto& cell : tile.geometry->cells) {
        const auto horizontal = column + cell.offsetX;
        const auto vertical = row + cell.offsetY;
        const auto depth = layer + cell.offsetZ;
        for (unsigned face = 0; face < 6; ++face) {
            if (!(cell.exposedFaces & (1U << face))) {
                continue;
            }
            const std::uint32_t word = horizontal | (vertical << 6U) | (depth << 12U) | (face << 18U) | (slot << 21U);
            require((word & 63U) == horizontal && ((word >> 6U) & 63U) == vertical && ((word >> 12U) & 63U) == depth &&
                        ((word >> 18U) & 7U) == face && (word >> 21U) == slot,
                    "page compression changed a native corner, face or texture slot");
        }
    }
}
} // namespace

void checkPageCapacity(const terrainStream::TerrainFrame& frame, const terrainDetail::Selection& selection) {
    std::map<VoxelIndex, std::vector<VoxelIndex>> groups;
    for (auto lower : selection.surfaceTiles) {
        groups[pageOf(lower)].push_back(lower);
    }
    std::size_t faces = 0, tiles = 0, storage = 0, compactFaces = 0, activePages = 0, atlasBytes = 0;
    for (const auto& [page, origins] : groups) {
        bool simple = true;
        std::size_t pageFaces = 0, cells = 0;
        require(origins.size() <= 8, "overlapping page owners");
        for (const auto lower : origins) {
            auto tile = terrainStream::reuseSurface(*frame.surface, lower, frame.coverage->source);
            if (!tile) {
                tile = std::make_shared<const terrainDetail::SurfaceTile>(
                    checked(terrainDetail::buildSurfaceTile(*frame.coverage, lower)));
            }
            ++tiles;
            storage += tile->storageBytes;
            pageFaces += tile->faceCount;
            cells += tile->geometry->cells.size();
            if (tile->singlePlane && !tile->geometry->cells.empty()) {
                require(tile->geometry->exposures.size() == 1, "isolated plane lost its material owner");
                checkWord(page, *tile);
            } else if (!tile->geometry->cells.empty()) {
                simple = false;
            }
        }
        if (pageFaces) {
            ++activePages;
            faces += pageFaces;
            compactFaces += simple ? pageFaces : 0;
            // Each atlas row stores 256 two-texel RGBA32F entries. For a general page
            // conservatively allow every exposed voxel to choose a different texture.
            atlasBytes += (simple ? 1 : (cells + 255) / 256) * 8192;
        }
    }
    const auto compactBytes = 4 * compactFaces + 16 * (faces - compactFaces);
    std::printf("all requested before overlap removal | %zu tiles %zu bytes | %zu pages atlas at most %zu bytes | "
                "%zu faces %zu bytes | %zu compact faces, mixed representation %zu bytes\n",
                tiles, storage, activePages, atlasBytes, faces, 16 * faces, compactFaces, compactBytes);
}
} // namespace derivean::engine::test::terrainChecks
