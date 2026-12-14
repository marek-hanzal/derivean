#pragma once
#include "gravity-scaling/ScalingBody.hpp"
#include "gravity/fn/Gravity.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <utility>

namespace derivean::simulation::test::gravityScaling {
using world::Vector3Double;

inline constexpr Vector3Double probeMeters{2 * halfWidthMeters, halfWidthMeters / 2, -halfWidthMeters / 4};
inline constexpr Vector3Double displacementMeters{3'000'000, -4'000'000, 5'000'000};

enum class Change { original, translated, rotated, reversed, exchanged, deformed };

template <typename Result> Result checked(std::expected<Result, std::string> result) {
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return std::move(*result);
}

// Right-handed orthonormal rows. With widths divisible by three even the rotated corners are exact.
inline Vector3Double turn(Vector3Double vector) {
    return {computeDotProduct(vector, {1, 2, 2}) / 3, computeDotProduct(vector, {2, 1, -2}) / 3,
            computeDotProduct(vector, {-2, 2, -1}) / 3};
}

inline Vector3Double position(Vector3Double original, Change change) {
    if (change == Change::translated) {
        return addVectors(original, displacementMeters);
    }
    if (change == Change::deformed) {
        // Piecewise linear shears of the lattice have distinct slopes at every layer.
        const auto [horizontal, vertical, depth] = original;
        return {horizontal + vertical * vertical / (16 * halfWidthMeters),
                vertical + depth * depth / (32 * halfWidthMeters),
                depth + horizontal * horizontal / (64 * halfWidthMeters)};
    }
    return change == Change::rotated ? turn(original) : original;
}

// First pair of adjacent cubes reflected across the plane Z = 0.
// Exchange all six component inventories at fixed geometry. The opposite outer cell stays untouched.
inline void exchangeNeighbors(std::vector<world::MaterialPointInput>& points) {
    for (std::size_t first = 0; first + 12 <= points.size(); first += 6) {
        if (points[first].extent.cornersMeters.back().coordinateZ != 0 ||
            points[first + 6].extent.cornersMeters.front().coordinateZ != 0) {
            continue;
        }
        for (std::size_t offset = 0; offset < 6; ++offset) {
            std::swap(points[first + offset].components, points[first + offset + 6].components);
        }
        return;
    }
    throw std::invalid_argument("Local exchange requires two neighbors across Z = 0");
}

inline world::MatterView inventory(unsigned cellsPerAxis, Shape shape, Change change) {
    auto points = scalingBody(cellsPerAxis, shape);
    if (change == Change::exchanged) {
        exchangeNeighbors(points);
    } else if (change == Change::reversed) {
        std::ranges::reverse(points);
    } else if (change != Change::original) {
        for (auto& point : points) {
            for (auto& corner : point.extent.cornersMeters) {
                corner = position(corner, change);
            }
        }
    }
    const auto revision = change == Change::original ? 1U : 2U;
    return checked(makeMatterView(points, revision, scalingLayout(cellsPerAxis)));
}

inline world::MatterView reindex(const world::MatterView& original) {
    auto layout = original->layout;
    layout.cellWidthMeters *= 1.5;
    const auto rebuilt = checked(rebuildIndex(original, layout));
    if (rebuilt->fields != original->fields) {
        throw std::runtime_error("Index rebuild replaced the S01 fields");
    }
    return rebuilt;
}
} // namespace derivean::simulation::test::gravityScaling
