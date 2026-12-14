#include "planet/fn/LocalTerrainRegions.hpp"

#include "voxel-stream/constant/RegionBudget.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-view/fn/VoxelView.hpp"

namespace derivean::application {
namespace {
using engine::voxelStream::RegionCoordinate;
using engine::voxelStream::maximumRequestedRegions;

std::uint64_t span(std::int64_t first, std::int64_t last) {
    return static_cast<std::uint64_t>(last) - static_cast<std::uint64_t>(first);
}

} // namespace

std::expected<std::vector<RegionCoordinate>, std::string>
localTerrainRegions(const engine::voxelView::Projection& projection) {
    const auto bounds = engine::voxelView::visibleBounds(projection);
    const auto first = engine::voxelStream::regionContaining(bounds.lowerMeters);
    const auto last = engine::voxelStream::regionContaining(bounds.upperMeters);
    if (!first || !last) {
        return std::unexpected("The local view exceeds the native grid.");
    }
    const auto columns = span(first->column, last->column);
    const auto rows = span(first->row, last->row);
    const auto layers = span(first->layer, last->layer);
    if (columns >= maximumRequestedRegions || rows >= maximumRequestedRegions || layers >= maximumRequestedRegions ||
        (columns + 1) * (rows + 1) * (layers + 1) > maximumRequestedRegions) {
        return std::unexpected("The local view exceeds the native region budget.");
    }
    std::vector<RegionCoordinate> regions;
    regions.reserve((columns + 1) * (rows + 1) * (layers + 1));
    for (std::uint64_t column = 0; column <= columns; ++column) {
        for (std::uint64_t row = 0; row <= rows; ++row) {
            for (std::uint64_t layer = 0; layer <= layers; ++layer) {
                regions.push_back({first->column + static_cast<std::int64_t>(column),
                                   first->row + static_cast<std::int64_t>(row),
                                   first->layer + static_cast<std::int64_t>(layer)});
            }
        }
    }
    return regions;
}
} // namespace derivean::application
