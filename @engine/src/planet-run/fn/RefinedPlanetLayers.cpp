#include "planet-run/fn/RefinedPlanetLayers.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-run/fn/CompositionRefinement.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <format>

namespace derivean::engine::planetRun {
std::expected<std::vector<std::size_t>, std::string> refinedPlanetLayers(const Snapshot& base,
                                                                         const world::MatterView& candidate) {
    const auto& original = *base.sample->matter;
    const auto& before = original.fields->extents;
    const auto& after = candidate->fields->extents;
    auto layers = base.layerByPoint;
    layers.resize(after.size());

    // S09e keeps the first child in its parent's slot and appends the remaining children.
    // The exact partition was already checked by the remap. Recover ancestry from the immutable base geometry.
    for (std::size_t point = 0; point < after.size(); ++point) {
        const auto& extent = after[point];
        if (point < before.size() && extent.cornersMeters == before[point].cornersMeters) {
            continue;
        }
        const auto center = world::volumeCentroid(extent);
        const auto owners = world::closedCandidates(original, {center, center});
        const auto parent = std::ranges::find_if(owners, [&](std::uint32_t owner) {
            return world::containsPosition(before[owner], center);
        });
        if (parent == owners.end() || (point < before.size() && *parent != point)) {
            return std::unexpected(std::format("No matching S08 parent for refined point {}", point));
        }
        const double childVolume = world::materialVolumeCubicMeters(extent);
        const double parentVolume = world::materialVolumeCubicMeters(before[*parent]);
        if (!(childVolume <= maximumChildVolumeFraction * parentVolume)) {
            return std::unexpected(
                std::format("Child {} volume {} m³ exceeds the fraction {} of parent {} volume {} m³", point,
                            childVolume, maximumChildVolumeFraction, *parent, parentVolume));
        }
        layers[point] = base.layerByPoint[*parent];
    }
    return layers;
}
} // namespace derivean::engine::planetRun
