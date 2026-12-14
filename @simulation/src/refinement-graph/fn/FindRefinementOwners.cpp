#include "refinement-graph/fn/FindRefinementOwners.hpp"

#include "material-geometry/fn/IntersectVolumeMomentsExact.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <expected>
#include <optional>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
std::expected<std::vector<std::uint32_t>, std::string> findRefinementOwners(const world::MatterView& matter,
                                                                            world::SpaceBox region,
                                                                            std::uint64_t& remainingTests) {
    auto owners = world::closedCandidates(*matter, region);
    if (owners.size() > remainingTests) {
        return std::unexpected("sample refinement owner test limit exhausted");
    }
    remainingTests -= owners.size();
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
    return owners;
}
} // namespace derivean::simulation::refinement
