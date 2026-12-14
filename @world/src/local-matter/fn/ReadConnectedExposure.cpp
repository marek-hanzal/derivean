#include "local-matter/fn/ReadLocalMatter.hpp"
#include "local-matter/schema/LocalMatterRegion.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-exposure/fn/SubtractCoveredFace.hpp"
#include <new>
#include <optional>
#include <stdexcept>

namespace derivean::world {
namespace {
std::optional<SpaceBox> joinedBox(SpaceBox source, SpaceBox adjacent) {
    if (!validBox(source) || !validBox(adjacent)) {
        return std::nullopt;
    }
    SpaceBox joined = source;
    bool touches = false;
    for (auto coordinate : coordinateAxes) {
        if (source.lowerMeters.*coordinate == adjacent.lowerMeters.*coordinate &&
            source.upperMeters.*coordinate == adjacent.upperMeters.*coordinate) {
            continue;
        }
        const bool sharedPlane = source.upperMeters.*coordinate == adjacent.lowerMeters.*coordinate ||
                                 source.lowerMeters.*coordinate == adjacent.upperMeters.*coordinate;
        if (!sharedPlane || touches) {
            return std::nullopt;
        }
        touches = true;
        joined.lowerMeters.*coordinate = std::min(source.lowerMeters.*coordinate, adjacent.lowerMeters.*coordinate);
        joined.upperMeters.*coordinate = std::max(source.upperMeters.*coordinate, adjacent.upperMeters.*coordinate);
    }
    return touches ? std::optional{joined} : std::nullopt;
}

std::size_t volumeIndex(const LocalMatterRegion& matter, std::uint32_t point) {
    const auto found = std::ranges::lower_bound(matter.volumes, point, {}, &LocalMatterVolume::point);
    return static_cast<std::size_t>(found - matter.volumes.begin());
}

bool contactHasArea(const LocalMatterRegion& matter, const SharedMatterFace& contact, SpaceBox box) {
    if (!boxesOverlap(contact.bounds, box, true)) {
        return false;
    }
    const auto& first = matter.volumes[contact.firstVolume];
    const auto& second = matter.volumes[contact.secondVolume];
    return hasSharedFaceArea(first.boundaries[contact.firstBoundary], second.boundaries[contact.secondBoundary],
                             first.localPlanes[contact.firstBoundary].dominantAxis, box);
}
} // namespace

std::expected<std::vector<ExposedMatterContribution>, std::string> readConnectedLocalExposure(
    const LocalMatter& matter, SpaceBox sourceBox, SpaceBox adjacentBox) try {
    const auto joined = joinedBox(sourceBox, adjacentBox);
    if (!matter || !joined || !containsBox(matter->bounds, *joined)) {
        return std::unexpected("connected exposure requires two face-adjacent boxes within the prepared matter region");
    }
    auto exposure = readLocalExposure(matter, adjacentBox);
    if (!exposure || exposure->empty()) {
        return exposure;
    }
    const auto source = readLocalVolume(matter, sourceBox);
    const auto participating = readLocalVolume(matter, *joined);
    if (!source || !participating) {
        return std::unexpected(source ? participating.error() : source.error());
    }
    if (source->empty()) {
        return std::vector<ExposedMatterContribution>{};
    }
    std::vector<bool> inside(matter->volumes.size());
    std::vector<bool> reached(matter->volumes.size());
    std::vector<std::size_t> pending;
    for (const auto& part : *participating) {
        inside[volumeIndex(*matter, part.point)] = true;
    }
    for (const auto& part : *source) {
        const auto index = volumeIndex(*matter, part.point);
        reached[index] = true;
        pending.push_back(index);
    }
    for (std::size_t current = 0; current < pending.size(); ++current) {
        const auto index = pending[current];
        for (const auto& contact : matter->boundary.contacts) {
            if (contact.firstVolume != index && contact.secondVolume != index) {
                continue;
            }
            const auto neighbor = contact.firstVolume == index ? contact.secondVolume : contact.firstVolume;
            if (inside[neighbor] && !reached[neighbor] && contactHasArea(*matter, contact, *joined)) {
                reached[neighbor] = true;
                pending.push_back(neighbor);
            }
        }
    }
    std::erase_if(*exposure, [&](const ExposedMatterContribution& contribution) {
        return !reached[volumeIndex(*matter, contribution.point)];
    });
    return exposure;
} catch (const std::bad_alloc&) {
    return std::unexpected("connected exposure allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("connected exposure capacity exceeded");
}
} // namespace derivean::world
