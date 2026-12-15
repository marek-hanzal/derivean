#include "terrain-detail/fn/BuildCoverage.hpp"
#include "terrain-boundary/fn/Exterior.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "terrain-revision/fn/BuildRegion.hpp"
#include "terrain-revision/fn/PlanCoverage.hpp"
#include <algorithm>
#include <map>
#include <stdexcept>

namespace derivean::engine::terrainDetail {
namespace {
using Groups = std::map<RegionIdentifier, std::vector<Triangle>>;

std::expected<Groups, std::string> rebuild(const world::MatterSnapshot& matter, const CoveragePlan& plan,
                                           std::stop_token cancellation) {
    const auto exposed = exterior(matter, plan.rebuild, cancellation);
    if (!exposed) {
        return std::unexpected(exposed.error());
    }
    Groups groups;
    for (const auto& triangle : *exposed) {
        const auto key = identifyRegion(matter.fields->extents[triangle.point]);
        if (!key) {
            return std::unexpected(key.error());
        }
        groups[*key].push_back(triangle);
    }
    return groups;
}

void retainGeometry(Groups& groups, const CoveragePlan& plan, const Coverage& previous) {
    for (const auto& original : previous.regions) {
        const auto retain = [&](const Triangle& triangle) {
            return plan.retain[triangle.point];
        };
        // Empty entries are whole-region references. A disappeared region has no entry.
        if (!groups.contains(original->identifier) && std::ranges::all_of(original->triangles, retain)) {
            groups.try_emplace(original->identifier);
        } else {
            for (const auto& triangle : original->triangles) {
                if (retain(triangle)) {
                    groups[original->identifier].push_back(triangle);
                }
            }
        }
    }
}

std::shared_ptr<const Region> earlierRegion(const Coverage* previous, RegionIdentifier identifier) {
    if (previous) {
        const auto found = std::ranges::lower_bound(previous->regions, identifier, {}, &Region::identifier);
        if (found != previous->regions.end() && (*found)->identifier == identifier) {
            return *found;
        }
    }
    return {};
}
} // namespace

std::expected<Coverage, std::string> buildCoverage(const voxelStream::Source& source, const Coverage* previous,
                                                   std::stop_token cancellation) try {
    if (!source.matter || !source.matter->fields || !source.material ||
        source.revision.revision != source.matter->fields->revision ||
        !source.material->belongsTo(source.matter->fields)) {
        return std::unexpected("Terrain requires the matching committed matter, revision and material");
    }
    if (source.matter->fields->extents.size() > maximumSourcePoints) {
        return std::unexpected("Terrain source point budget exceeded");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Terrain coverage cancelled");
    }
    if (previous && source == previous->source) {
        auto result = *previous;
        result.reusedRegionCount = result.regions.size();
        return result;
    }
    if (previous && (source.revision.runIdentity != previous->source.revision.runIdentity ||
                     source.revision.revision <= previous->source.revision.revision)) {
        previous = nullptr;
    }
    const auto plan = planCoverage(*source.matter, previous, cancellation);
    if (!plan) {
        return std::unexpected(plan.error());
    }
    auto groups = rebuild(*source.matter, *plan, cancellation);
    if (!groups) {
        return std::unexpected(groups.error());
    }
    if (previous) {
        retainGeometry(*groups, *plan, *previous);
    }
    Coverage result{source, {}};
    result.regions.reserve(groups->size());
    result.storageBytes = sizeof(Coverage) + result.regions.capacity() * sizeof(std::shared_ptr<const Region>);
    for (auto& [identifier, triangles] : *groups) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Terrain coverage cancelled");
        }
        // Keep the same order as a cold build. Each owner's fragments already have canonical face order.
        std::ranges::stable_sort(triangles, {}, &Triangle::point);
        const auto original = earlierRegion(previous, identifier);
        auto region = buildRegion(source, identifier, std::move(triangles), previous, original);
        result.triangleCount += region->triangles.size();
        if (result.triangleCount > maximumBoundaryTriangles) {
            return std::unexpected("Terrain coverage triangle budget exceeded");
        }
        result.storageBytes += sizeof(Region) + region->triangles.capacity() * sizeof(Triangle);
        result.reusedRegionCount += region == original;
        result.regions.push_back(std::move(region));
    }
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected("Terrain allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("Terrain storage capacity exceeded");
}
} // namespace derivean::engine::terrainDetail
