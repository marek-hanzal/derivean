#include "CheckPageCapacity.hpp"
#include "CheckSurfacePage.hpp"
#include "PageAllocationCounter.hpp"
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
    std::size_t compactPages = 0, reservedBytes = 0, uploadBytes = 0;
    PageAllocationCounter counter;
    for (const auto& [page, origins] : groups) {
        std::vector<terrainStream::SurfaceSet::Tile> members;
        std::size_t pageFaces = 0, textureBound = 0, extraChannels = 0;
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
            textureBound += terrainDetail::surfaceTextureBound(*tile->geometry);
            extraChannels += terrainDetail::surfaceExtraChannels(*tile->geometry);
            if (tile->singlePlane && !tile->geometry->cells.empty()) {
                require(tile->geometry->exposures.size() == 1, "isolated plane lost its material owner");
            }
            members.push_back(std::move(tile));
        }
        const bool compact = terrainDetail::surfaceFaceStrideBytes(textureBound) == sizeof(std::uint32_t);
        if (pageFaces && compact) {
            // Reserve and examine the exact contiguous byte span a page can upload.
            // Device transfers and atlas identities are checked separately by the renderer.
            ++compactPages;
            std::pmr::vector<std::uint32_t> words(&counter);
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
            compactFaces += compact ? pageFaces : 0;
            atlasBytes += terrainDetail::surfaceAtlasBytes(textureBound, extraChannels);
        }
    }
    require(counter.balanced(compactPages, reservedBytes), "expected one balanced allocation per compact page");
    require(uploadBytes == 4 * compactFaces && reservedBytes >= uploadBytes, "page packing lost a wall");
    const auto compactBytes = uploadBytes + 16 * (faces - compactFaces);
    if (!frame.surface->budgetExceeded) {
        require(frame.surface->faceBytes == compactBytes && frame.surface->atlasBytes == atlasBytes &&
                    frame.surface->storageBytes == storage,
                "admission totals differ from independently grouped pages");
    }
    std::printf("all requested before overlap removal | %zu tiles %zu bytes | %zu pages atlas at most %zu bytes | "
                "%zu faces %zu bytes | %zu compact faces, %zu allocations %zu bytes, upload span %zu bytes, mixed "
                "representation %zu bytes\n",
                tiles, storage, activePages, atlasBytes, faces, 16 * faces, compactFaces, counter.allocationCount(),
                reservedBytes, uploadBytes, compactBytes);
}
} // namespace derivean::engine::test::terrainChecks
