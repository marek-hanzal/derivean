#include "refinement-graph/fn/RestrictRefinementOwners.hpp"

#include "material-geometry/fn/IntersectVolumeMomentsExact.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <expected>
#include <optional>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
std::expected<void, std::string> restrictRefinementOwners(const world::MatterView& matter, world::SpaceBox region,
                                                          std::vector<std::uint32_t>& owners) {
    std::optional<std::string> failure;
    std::erase_if(owners, [&](std::uint32_t owner) {
        const auto& extent = matter->fields->extents[owner];
        const auto intersection = world::intersectVolumeMomentsExact(extent, region, extent.cornersMeters.front());
        if (!intersection) {
            failure = "refinement support intersection failed";
            return true;
        }
        return intersection->vertices.empty();
    });
    if (failure) {
        return std::unexpected(*failure);
    }
    return {};
}
} // namespace derivean::simulation::refinement
