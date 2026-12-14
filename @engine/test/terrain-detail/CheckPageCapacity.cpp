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
    std::size_t reservedBytes = 0, uploadBytes = 0;
    for (const auto& [page, origins] : groups) {
        std::vector<terrainStream::SurfaceSet::Tile> members;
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
            } else if (!tile->geometry->cells.empty()) {
                simple = false;
            }
            members.push_back(std::move(tile));
        }
        if (pageFaces && simple) {
            // Reserve and examine the exact contiguous byte span a page can upload.
            // Device transfers and atlas identities are checked separately by the renderer.
            std::vector<std::uint32_t> words;
            words.reserve(pageFaces);
            for (const auto& tile : members) {
                checkSurfaceWords(page, *tile, words);
            }
            reservedBytes += words.capacity() * sizeof(std::uint32_t);
            uploadBytes += std::as_bytes(std::span(words)).size();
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
    require(uploadBytes == 4 * compactFaces && reservedBytes >= uploadBytes, "page packing lost a wall");
    const auto compactBytes = uploadBytes + 16 * (faces - compactFaces);
    std::printf("all requested before overlap removal | %zu tiles %zu bytes | %zu pages atlas at most %zu bytes | "
                "%zu faces %zu bytes | %zu compact faces, allocation %zu bytes, upload span %zu bytes, mixed "
                "representation %zu bytes\n",
                tiles, storage, activePages, atlasBytes, faces, 16 * faces, compactFaces, reservedBytes, uploadBytes,
                compactBytes);
}
} // namespace derivean::engine::test::terrainChecks
