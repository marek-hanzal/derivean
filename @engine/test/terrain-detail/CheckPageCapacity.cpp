#include "CheckPageCapacity.hpp"
#include "CheckSurfacePage.hpp"
#include "PageAllocationCounter.hpp"
#include "TerrainControls.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include <map>

namespace derivean::engine::test::terrainChecks {
using voxelGrid::VoxelIndex;

void checkPageCapacity(const terrainStream::SurfaceSet& set) {
    std::map<VoxelIndex, std::vector<const terrainDetail::SurfaceTile*>> groups;
    for (const auto& tile : set.tiles) {
        groups[terrainDetail::surfacePageOrigin(tile->box.lower)].push_back(tile.get());
    }
    std::size_t faces = 0, storage = 0, faceBytes = 0, atlasBytes = 0, compactPages = 0, reservedBytes = 0;
    PageAllocationCounter counter;
    for (const auto& [page, members] : groups) {
        std::size_t pageFaces = 0, textureBound = 0, extraChannels = 0;
        require(members.size() <= 8, "overlapping page owners");
        for (const auto* tile : members) {
            storage += tile->storageBytes;
            pageFaces += tile->faceCount;
            textureBound += terrainDetail::surfaceTextureBound(*tile->geometry);
            extraChannels += terrainDetail::surfaceExtraChannels(*tile->geometry);
            if (tile->singlePlane && !tile->geometry->cells.empty()) {
                require(tile->geometry->exposures.size() == 1, "isolated plane lost its material owner");
            }
        }
        faces += pageFaces;
        const auto stride = terrainDetail::surfaceFaceStrideBytes(textureBound);
        faceBytes += stride * pageFaces;
        atlasBytes += terrainDetail::surfaceAtlasBytes(textureBound, extraChannels);
        if (pageFaces && stride == sizeof(std::uint32_t)) {
            ++compactPages;
            std::pmr::vector<std::uint32_t> words(&counter);
            words.reserve(pageFaces);
            for (const auto& tile : members) {
                checkSurfaceWords(page, *tile, words);
            }
            reservedBytes += words.capacity() * sizeof(std::uint32_t);
            require(std::as_bytes(std::span(words)).size() == stride * pageFaces, "page packing lost a wall");
        }
    }
    require(counter.balanced(compactPages, reservedBytes), "expected one balanced allocation per compact page");
    require(set.faceBytes == faceBytes && set.atlasBytes == atlasBytes && set.storageBytes == storage &&
                set.faceCount == faces,
            "admission totals differ from independently grouped pages");
}
} // namespace derivean::engine::test::terrainChecks
