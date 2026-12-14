#include "refinement-graph/fn/InspectRefinementOwners.hpp"

#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-budget/schema/RefinementGroupInspection.hpp"
#include "refinement-graph/fn/RestrictRefinementOwners.hpp"
#include "refinement-graph/schema/RefinementOwnerSearch.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <map>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::simulation::refinement {
namespace {
RefinementSupportKey supportKey(world::SpaceBox region) {
    return {region.lowerMeters.coordinateX, region.lowerMeters.coordinateY, region.lowerMeters.coordinateZ,
            region.upperMeters.coordinateX, region.upperMeters.coordinateY, region.upperMeters.coordinateZ};
}

bool activeSpaceRequest(const RefinementOwnerSearch& search, std::size_t index) {
    return search.candidates[index].request.change.axis == RefinementAxis::space && !search.futureStarts[index];
}
} // namespace

std::expected<RefinementGroupInspection, std::string> inspectRefinementOwners(RefinementOwnerSearch& search,
                                                                              std::span<const std::size_t> group,
                                                                              std::uint64_t availableTests) {
    const bool zeroDeclaredWork = std::ranges::all_of(group, [&](std::size_t index) {
        return search.candidates[index].cost.work == 0;
    });
    if (zeroDeclaredWork) {
        // Even a zero estimate must leave room for the S03 change, such as a cut at a later onset.
        if (availableTests == 0) {
            return RefinementGroupInspection{0, "the refinement change needs at least one unit of work"};
        }
        --availableTests;
    }
    const std::string absentMatter = "the accuracy region contains no refinable matter";
    std::map<RefinementSupportKey, std::pair<world::SpaceBox, std::vector<std::uint32_t>>> pending;
    // Count the broad candidates for every new support before testing any exact intersection in the group.
    for (const auto index : group) {
        if (!activeSpaceRequest(search, index)) {
            continue;
        }
        const auto region = search.candidates[index].request.region.accuracy;
        const auto key = supportKey(region);
        if (const auto previous = search.inspected.find(key); previous != search.inspected.end()) {
            if (previous->second->empty()) {
                return RefinementGroupInspection{0, absentMatter};
            }
            continue;
        }
        if (pending.contains(key)) {
            continue;
        }
        auto candidates = world::closedCandidates(*search.matter, region);
        if (candidates.empty()) {
            search.inspected.emplace(key, std::make_shared<const std::vector<std::uint32_t>>());
            return RefinementGroupInspection{0, absentMatter};
        }
        if (candidates.size() > availableTests) {
            return RefinementGroupInspection{0, "sample refinement owner test limit exhausted"};
        }
        availableTests -= candidates.size();
        pending.emplace(key, std::pair{region, std::move(candidates)});
    }

    std::uint64_t tested = 0;
    for (auto& [key, support] : pending) {
        auto& [region, candidates] = support;
        tested += candidates.size();
        if (auto restricted = restrictRefinementOwners(search.matter, region, candidates); !restricted) {
            return std::unexpected(restricted.error());
        }
        const auto found =
            search.inspected.emplace(key, std::make_shared<const std::vector<std::uint32_t>>(std::move(candidates)));
        if (found.first->second->empty()) {
            return RefinementGroupInspection{tested, absentMatter};
        }
    }

    for (const auto index : group) {
        if (activeSpaceRequest(search, index)) {
            search.owners[index] = search.inspected.at(supportKey(search.candidates[index].request.region.accuracy));
        }
    }
    return RefinementGroupInspection{tested};
}
} // namespace derivean::simulation::refinement
