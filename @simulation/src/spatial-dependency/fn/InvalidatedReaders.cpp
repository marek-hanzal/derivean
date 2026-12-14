#include "spatial-dependency/fn/InvalidatedReaders.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "spatial-dependency/fn/ClosedSpatialRegion.hpp"
#include "spatial-dependency/schema/SpatialChange.hpp"
#include "spatial-dependency/schema/SpatialRead.hpp"
#include <algorithm>
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
std::expected<std::vector<std::size_t>, std::string> invalidatedReaders(std::span<const SpatialRead> reads,
                                                                        std::span<const SpatialChange> changes) {
    for (const auto& change : changes) {
        if ((change.field && change.field->empty()) || !validClosedSpatialRegion(change.region)) {
            return std::unexpected("invalid spatial change");
        }
    }

    std::vector<std::size_t> result;
    for (const auto& read : reads) {
        if (read.field.empty() || !validClosedSpatialRegion(read.region)) {
            return std::unexpected("invalid spatial read");
        }
        if (std::ranges::any_of(changes, [&](const SpatialChange& change) {
                return (!change.field || *change.field == read.field) &&
                       world::boxesOverlap(change.region, read.region, true);
            })) {
            result.push_back(read.reader);
        }
    }
    std::ranges::sort(result);
    result.erase(std::ranges::unique(result).begin(), result.end());
    return result;
}
} // namespace derivean::simulation::refinement
