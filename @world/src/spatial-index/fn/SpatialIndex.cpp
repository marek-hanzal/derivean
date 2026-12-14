#include "spatial-index/fn/SpatialIndex.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace derivean::world {
namespace {

using Cell = decltype(SpatialEntry::cell);

bool supportedLayout(SpatialLayout layout) {
    if (!validBox(layout.coverage) || !(layout.cellWidthMeters > 0) || !std::isfinite(layout.cellWidthMeters)) {
        return false;
    }
    for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        if (layout.coverage.lowerMeters.*component / layout.cellWidthMeters <
                std::numeric_limits<std::int32_t>::min() ||
            layout.coverage.upperMeters.*component / layout.cellWidthMeters >
                std::numeric_limits<std::int32_t>::max()) {
            return false;
        }
    }
    return true;
}

Cell cellAt(Vector3Double position, double spacing) {
    return {static_cast<std::int32_t>(std::floor(position.coordinateX / spacing)),
            static_cast<std::int32_t>(std::floor(position.coordinateY / spacing)),
            static_cast<std::int32_t>(std::floor(position.coordinateZ / spacing))};
}

// A volume only needs cells with interior samples. Use the same binary64 mapping as a point
// just inside the upper boundary, including when the cell width is not exactly representable.
Cell lastInteriorCell(SpaceBox box, double spacing) {
    auto upper = box.upperMeters;
    for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        upper.*component = std::nextafter(upper.*component, box.lowerMeters.*component);
    }
    return cellAt(upper, spacing);
}

bool covered(SpaceBox box, SpaceBox coverage) {
    for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        if (box.lowerMeters.*component < coverage.lowerMeters.*component ||
            box.upperMeters.*component > coverage.upperMeters.*component) {
            return false;
        }
    }
    return true;
}

bool overlappingBounds(SpaceBox first, SpaceBox second) {
    for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        if (first.lowerMeters.*component >= second.upperMeters.*component ||
            second.lowerMeters.*component >= first.upperMeters.*component) {
            return false;
        }
    }
    return true;
}

bool hasOverlap(const MatterSnapshot& snapshot) {
    const auto& entries = snapshot.entries;
    const auto& volumes = snapshot.fields->extents;
    std::vector<SpaceBox> bounds;
    bounds.reserve(volumes.size());
    for (const auto& volume : volumes) {
        bounds.push_back(volumeBounds(volume));
    }
    for (std::size_t index = 0; index < entries.size(); ++index) {
        const auto& first = entries[index];
        for (std::size_t other = index + 1; other < entries.size() && entries[other].cell == first.cell; ++other) {
            const auto second = entries[other].point;
            if (!overlappingBounds(bounds[first.point], bounds[second])) {
                continue;
            }
            // Only the lowest common cell owns the pair, even for points crossing many cells.
            const auto firstLower = cellAt(bounds[first.point].lowerMeters, snapshot.layout.cellWidthMeters);
            const auto secondLower = cellAt(bounds[second].lowerMeters, snapshot.layout.cellWidthMeters);
            Cell shared{};
            std::ranges::transform(firstLower, secondLower, shared.begin(), [](auto firstIndex, auto secondIndex) {
                return std::max(firstIndex, secondIndex);
            });
            if (first.cell == shared && interiorsIntersect(volumes[first.point], volumes[second])) {
                return true;
            }
        }
    }
    return false;
}

std::expected<MatterView, std::string> buildIndex(std::shared_ptr<const MaterialFields> fields, SpatialLayout layout,
                                                  bool validateOverlap) {
    if (!supportedLayout(layout)) {
        return std::unexpected("invalid index bounds, cell width or coordinate range");
    }
    auto snapshot = std::make_shared<MatterSnapshot>();
    snapshot->fields = std::move(fields);
    snapshot->layout = layout;
    auto& entries = snapshot->entries;
    const auto& volumes = snapshot->fields->extents;
    std::size_t total = 0;
    const auto capacity = std::min(layout.maximumReferences, entries.max_size());
    for (const auto& volume : volumes) {
        const auto bounds = volumeBounds(volume);
        if (!covered(bounds, layout.coverage)) {
            return std::unexpected("index does not cover all matter");
        }
        const auto lower = cellAt(bounds.lowerMeters, layout.cellWidthMeters);
        const auto upper = lastInteriorCell(bounds, layout.cellWidthMeters);
        std::size_t count = 1;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto width = static_cast<std::size_t>(static_cast<std::int64_t>(upper[axis]) - lower[axis] + 1);
            if (count > (capacity - total) / width) {
                return std::unexpected("spatial reference capacity exceeded");
            }
            count *= width;
        }
        total += count;
    }
    entries.reserve(total);
    for (std::uint32_t point = 0; point < volumes.size(); ++point) {
        const auto bounds = volumeBounds(volumes[point]);
        const auto lower = cellAt(bounds.lowerMeters, layout.cellWidthMeters);
        const auto upper = lastInteriorCell(bounds, layout.cellWidthMeters);
        for (std::int64_t column = lower[0]; column <= upper[0]; ++column) {
            for (std::int64_t row = lower[1]; row <= upper[1]; ++row) {
                for (std::int64_t layer = lower[2]; layer <= upper[2]; ++layer) {
                    entries.push_back({{static_cast<std::int32_t>(column), static_cast<std::int32_t>(row),
                                        static_cast<std::int32_t>(layer)},
                                       point});
                }
            }
        }
    }
    std::ranges::sort(entries);
    if (validateOverlap && hasOverlap(*snapshot)) {
        return std::unexpected("material interiors overlap");
    }
    return snapshot;
}
} // namespace

std::expected<MatterView, std::string> makeMatterView(std::span<const MaterialPointInput> points,
                                                      std::uint64_t revision, SpatialLayout layout) try {
    auto fields = assembleMaterialFields(points, revision);
    if (!fields) {
        return std::unexpected(fields.error());
    }
    return buildIndex(std::move(*fields), layout, true);
} catch (const std::bad_alloc&) {
    return std::unexpected("matter allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("matter storage capacity exceeded");
}

std::expected<MatterView, std::string> rebuildIndex(const MatterView& current, SpatialLayout layout) try {
    if (!current) {
        return std::unexpected("no committed matter");
    }
    return buildIndex(current->fields, layout, false);
} catch (const std::bad_alloc&) {
    return std::unexpected("index allocation failed");
}

std::size_t indexStorageBytes(const MatterSnapshot& snapshot) {
    return sizeof(snapshot) + snapshot.entries.capacity() * sizeof(SpatialEntry);
}

namespace {
std::vector<std::uint32_t> collectCandidates(const MatterSnapshot& snapshot, SpaceBox bounds, bool closed) {
    const auto& layout = snapshot.layout;
    for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        bounds.lowerMeters.*component = std::max(bounds.lowerMeters.*component, layout.coverage.lowerMeters.*component);
        bounds.upperMeters.*component = std::min(bounds.upperMeters.*component, layout.coverage.upperMeters.*component);
        if (bounds.upperMeters.*component < bounds.lowerMeters.*component) {
            return {};
        }
    }
    // A closed query can touch an owner stored up through the last cell at its interior upper bound.
    // Use that same preceding coordinate at the query's lower bound, even for an inexact cell width.
    auto first = bounds.lowerMeters;
    for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        if (closed || first.*component == bounds.upperMeters.*component) {
            first.*component = std::nextafter(first.*component, layout.coverage.lowerMeters.*component);
        }
    }
    const auto lower = cellAt(first, layout.cellWidthMeters);
    const auto upper =
        closed ? cellAt(bounds.upperMeters, layout.cellWidthMeters) : lastInteriorCell(bounds, layout.cellWidthMeters);
    const auto start = std::ranges::lower_bound(snapshot.entries, lower, {}, &SpatialEntry::cell);
    std::vector<std::uint32_t> points;
    for (auto entry = start; entry != snapshot.entries.end() && entry->cell <= upper; ++entry) {
        const auto& cell = entry->cell;
        if (cell[1] >= lower[1] && cell[1] <= upper[1] && cell[2] >= lower[2] && cell[2] <= upper[2]) {
            points.push_back(entry->point);
        }
    }
    if (lower == upper) {
        return points;
    }
    std::ranges::sort(points);
    points.erase(std::unique(points.begin(), points.end()), points.end());
    return points;
}
} // namespace

std::vector<std::uint32_t> candidates(const MatterSnapshot& snapshot, SpaceBox bounds) {
    return collectCandidates(snapshot, bounds, false);
}

std::vector<std::uint32_t> closedCandidates(const MatterSnapshot& snapshot, SpaceBox bounds) {
    return collectCandidates(snapshot, bounds, true);
}
} // namespace derivean::world
