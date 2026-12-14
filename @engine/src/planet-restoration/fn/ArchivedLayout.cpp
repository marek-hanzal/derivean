#include "planet-restoration/fn/ArchivedLayout.hpp"
#include "planet-restoration/fn/PartitionedSupports.hpp"
#include "planet-restoration/fn/RestoreInventory.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::engine::planetRestoration {
namespace {
constexpr std::size_t layerCount = 4;
constexpr std::size_t ringCount = layerCount + 1;

double radius(world::Vector3Double position) {
    return computeVectorLength(position);
}

std::expected<std::array<double, ringCount>, std::string> ringRadii(std::span<const world::MaterialVolume> supports) {
    std::vector<double> radii;
    radii.reserve(supports.size() * 4);
    for (const auto& support : supports) {
        for (const auto corner : support.cornersMeters) {
            radii.push_back(radius(corner));
        }
    }
    if (!std::ranges::all_of(radii, [](double value) {
            return std::isfinite(value);
        })) {
        return std::unexpected("Non-finite S08 support radius");
    }
    std::ranges::sort(radii);
    std::array<double, ringCount> result{};
    // A unit S06 vertex is normalized and scaled in binary64. The norm, three scaled products and a
    // second norm each round; 32 epsilons accommodates those operations and both endpoints of a band.
    constexpr double relativeRoundoff = 32 * std::numeric_limits<double>::epsilon();
    std::size_t bands = 1; // The innermost radius is the exact origin.
    for (const double radiusMeters : radii) {
        if (radiusMeters - result[bands - 1] <= relativeRoundoff * radiusMeters) {
            continue;
        }
        if (bands == result.size()) {
            return std::unexpected("S08 supports have extra radial boundaries");
        }
        result[bands++] = radiusMeters;
    }
    if (bands != result.size()) {
        return std::unexpected("S08 supports are missing radial boundaries");
    }
    return result;
}

std::expected<void, std::string> checkOrigin(std::span<const world::MaterialVolume> supports,
                                             std::span<const std::size_t> layers) {
    const auto rings = ringRadii(supports);
    if (!rings) {
        return std::unexpected(rings.error());
    }
    std::array<std::size_t, layerCount> counts{};
    for (std::size_t owner = 0; owner < supports.size(); ++owner) {
        std::array<double, 4> corners{};
        std::ranges::transform(supports[owner].cornersMeters, corners.begin(), radius);
        const auto [lowerMeters, upperMeters] = std::ranges::minmax(corners);
        const auto ringIndex = [&](double radiusMeters) {
            return static_cast<std::size_t>(std::ranges::upper_bound(*rings, radiusMeters) - rings->begin() - 1);
        };
        const auto layer = layers[owner];
        if (ringIndex(lowerMeters) != layer || ringIndex(upperMeters) != layer + 1) {
            return std::unexpected(
                std::format("S09 layer {} reference at point {} disagrees with its S08 support", layer, owner));
        }
        ++counts[layer];
    }

    // The S06 generator assigns one central tetrahedron and three per outer layer to each face.
    // Validate the inventory size of each composition group without prescribing point or corner order.
    const std::size_t faceCount = supports.size() / (1 + 3 * (layerCount - 1));
    if (counts != std::array{faceCount, 3 * faceCount, 3 * faceCount, 3 * faceCount}) {
        return std::unexpected("S08 support counts disagree with the recorded initial resolution");
    }
    return {};
}
} // namespace

std::expected<world::SpatialLayout, std::string> archivedLayout(const world::MaterialFields& fields,
                                                                std::span<const std::size_t> layers,
                                                                std::size_t initialPointCount, bool refinementAllowed) {
    if (fields.extents.empty() || layers.size() != fields.extents.size()) {
        return std::unexpected("Incomplete S01 points or layer references");
    }
    for (std::size_t owner = 0; owner < layers.size(); ++owner) {
        if (layers[owner] >= layerCount) {
            return std::unexpected(std::format("Invalid S09 layer {} reference at point {}", layers[owner], owner));
        }
    }
    if (!refinementAllowed && fields.extents.size() != initialPointCount) {
        return std::unexpected("The saved boundary or mixing amplitude requires the declared initial point count");
    }
    const auto supports = recoverSupports(fields, layers, initialPointCount);
    if (!supports) {
        return std::unexpected(supports.error());
    }
    if (auto valid = checkOrigin(*supports, layers); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    // The executive uses the original index capacity when it assigns a refinement work budget.
    return restoreLayout(*supports);
}
} // namespace derivean::engine::planetRestoration
