#include "voxel-stream/constant/RegionBudget.hpp"
#include "voxel-stream/service/RegionStreamState.hpp"
#include <algorithm>

namespace derivean::engine::voxelStream {
void RegionStream::State::planAhead(std::span<const RegionCoordinate> coordinates) {
    ahead.assign(coordinates.begin(), coordinates.end());
    nextAhead = 0;
}

void RegionStream::State::retain(RegionCoordinate region, std::shared_ptr<const RegionProduct> product,
                                 std::list<CachedRegion>& retired) {
    // All visible products fit together by admission. Never evict one to make room for a speculative neighbour.
    auto candidate = cache.begin();
    while (cache.size() >= maximumCachedRegions || product->geometryBytes > maximumGeometryBytes - cacheBytes) {
        while (std::ranges::contains(frame->regions, candidate->coordinate, &RegionEntry::coordinate)) {
            ++candidate;
        }
        cacheBytes -= candidate->product->geometryBytes;
        retired.splice(retired.end(), cache, candidate++);
    }
    cacheBytes += product->geometryBytes;
    cache.push_back({region, std::move(product)});
}
} // namespace derivean::engine::voxelStream
