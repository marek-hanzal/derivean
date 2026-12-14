#include "CheckPageCapacity.hpp"
#include "CheckSurfacePage.hpp"
#include "TerrainControls.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include <algorithm>
#include <cstdio>
#include <map>

namespace derivean::engine::test::terrainChecks {
using voxelGrid::VoxelIndex;

void checkPageCapacity(const terrainStream::TerrainFrame& frame, const terrainDetail::Selection& selection) {
    std::map<VoxelIndex, std::vector<VoxelIndex>> groups;
    for (auto lower : selection.surfaceTiles) {
        groups[terrainDetail::surfacePageOrigin(lower)].push_back(lower);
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
                checkSurfaceWords(page, *tile);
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
