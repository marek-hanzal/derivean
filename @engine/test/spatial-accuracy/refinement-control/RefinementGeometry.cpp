#include "RefinementGeometry.hpp"

#include "../SpatialReadingFixtures.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <format>
#include <span>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
namespace {
bool sameSupport(const world::MaterialVolume& first, const world::MaterialVolume& second) {
    return std::ranges::is_permutation(first.cornersMeters, second.cornersMeters);
}

bool containsClosed(const world::MaterialVolume& parent, world::Vector3Double position) {
    const auto& corners = parent.cornersMeters;
    for (std::size_t face = 0; face < corners.size(); ++face) {
        const auto origin = corners[face];
        const world::DirectedSegment first{origin, corners[(face + 1) % corners.size()]};
        const world::DirectedSegment second{origin, corners[(face + 2) % corners.size()]};
        const auto side = world::orientationSign(first, second, {origin, position});
        if (side != 0 &&
            side != world::orientationSign(first, second, {origin, corners[(face + 3) % corners.size()]})) {
            return false;
        }
    }
    return true;
}
} // namespace

bool hasUnsplitParent(const world::MatterView& before, const world::MatterView& current, world::SpaceBox region) {
    // The test demand spans the full cross-section, and each original tetrahedron belongs to one X slab.
    return std::ranges::any_of(before->fields->extents, [&](const auto& parent) {
        return world::boxesOverlap(world::volumeBounds(parent), region, false) &&
               std::ranges::any_of(current->fields->extents, [&](const auto& extent) {
                   return sameSupport(parent, extent);
               });
    });
}

PartitionGeometry checkPartitionGeometry(const world::MatterView& before, const world::MatterView& after,
                                         std::span<const world::SpaceBox> expectedRegions) {
    PartitionGeometry result;
    const auto& extents = after->fields->extents;
    std::vector<bool> assigned(extents.size());
    for (const auto& parent : before->fields->extents) {
        const auto footprint = world::volumeBounds(parent);
        const bool shouldSplit = std::ranges::any_of(expectedRegions, [&](const auto& region) {
            return world::boxesOverlap(footprint, region, false);
        });

        std::vector<const world::MaterialVolume*> descendants;
        world::ExactMaterialFieldNumber totalVolume = 0;
        for (std::size_t index = 0; index < extents.size(); ++index) {
            const auto& extent = extents[index];
            if (!world::containsBox(footprint, world::volumeBounds(extent)) ||
                !std::ranges::all_of(extent.cornersMeters, [&](auto corner) {
                    return containsClosed(parent, corner);
                })) {
                continue;
            }
            fixtures::require(!assigned[index], "refinement control descendant has more than one original support");
            fixtures::require(std::ranges::none_of(descendants,
                                                   [&](const auto* sibling) {
                                                       return world::interiorsIntersect(extent, *sibling);
                                                   }),
                              "refinement control descendants overlap inside their original support");
            assigned[index] = true;
            descendants.push_back(&extent);
            totalVolume += world::exactMaterialFieldGeometry(extent).volumeCubicMeters;
        }

        fixtures::require(totalVolume == world::exactMaterialFieldGeometry(parent).volumeCubicMeters,
                          "refinement control descendants do not cover the exact original volume");
        const auto location =
            std::format("x=[{}, {}] m", footprint.lowerMeters.coordinateX, footprint.upperMeters.coordinateX);
        if (shouldSplit) {
            fixtures::require(descendants.size() > 1,
                              "refinement control did not split the requested parent at " + location);
            ++result.splitParents;
            for (const auto* child : descendants) {
                result.introducedInteriorX |= std::ranges::any_of(child->cornersMeters, [&](const auto& corner) {
                    return corner.coordinateX > footprint.lowerMeters.coordinateX &&
                           corner.coordinateX < footprint.upperMeters.coordinateX;
                });
            }
            const std::array interval{footprint.lowerMeters.coordinateX, footprint.upperMeters.coordinateX};
            if (std::ranges::find(result.footprints, interval) == result.footprints.end()) {
                result.footprints.push_back(interval);
            }
        } else {
            fixtures::require(descendants.size() == 1 && sameSupport(parent, *descendants.front()),
                              "refinement control changed an untouched parent at " + location);
        }
    }
    fixtures::require(std::ranges::all_of(assigned,
                                          [](bool claimed) {
                                              return claimed;
                                          }),
                      "refinement control partition has geometry outside its original parents");
    std::ranges::sort(result.footprints);
    return result;
}
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
