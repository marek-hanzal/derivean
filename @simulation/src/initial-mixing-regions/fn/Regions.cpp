#include "initial-mixing-regions/fn/Regions.hpp"
#include "initial-mixing-regions/fn/Philox.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::initialMixing {
namespace {
double coordinate(std::uint32_t word) {
    return (static_cast<double>(word) + 0.5) * 0x1p-31 - 1;
}

double sample(const Centers& centers, double squaredLength, world::Vector3Double position) {
    double iron = 0;
    double silicate = 0;
    for (std::size_t region = 0; region < centers.size(); ++region) {
        const double squaredDistance = computeVectorLengthSquared(subtractVectors(position, centers[region]));
        const double remaining = std::max(0.0, 1 - squaredDistance / squaredLength);
        auto& contribution = region % 2 == 0 ? iron : silicate;
        contribution += remaining * remaining;
    }
    return (iron - silicate) / (1 + iron + silicate);
}
} // namespace

std::expected<Centers, std::string> chooseCenters(std::uint64_t seed, double outerRadiusMeters) {
    if (!(outerRadiusMeters > 0 && std::isnormal(outerRadiusMeters * outerRadiusMeters))) {
        return std::unexpected(
            std::format("mixing requires a positive radius with representable square, got {} m", outerRadiusMeters));
    }
    Centers centers;
    for (std::uint32_t region = 0; region < centers.size(); ++region) {
        for (std::uint32_t attempt = 0;; ++attempt) {
            if (attempt == 128) {
                return std::unexpected(std::format("mixing seed {} region {} exhausted interior draws", seed, region));
            }
            const auto words = philox(seed, {region / 2, region % 2, attempt, algorithmVersion});
            const world::Vector3Double trial{coordinate(words[0]), coordinate(words[1]), coordinate(words[2])};
            if (computeVectorLengthSquared(trial) < 1) {
                // Even the coarsest S07 icosahedron contains the ball of radius 3R/4.
                centers[region] = scaleVector(trial, 0.75 * outerRadiusMeters);
                break;
            }
        }
    }
    return centers;
}

double regionWeight(const Centers& centers, double squaredLength, const world::MaterialVolume& extent) {
    const auto centroid = volumeCentroid(extent);
    double sum = 0;
    // Match the first two spatial moments of the occupied volume. See docs/seeded-region.md.
    for (const auto& corner : extent.cornersMeters) {
        const auto offset = scaleVector(subtractVectors(corner, centroid), 1 / std::sqrt(5.0));
        sum += sample(centers, squaredLength, addVectors(centroid, offset));
    }
    return 0.25 * sum;
}
} // namespace derivean::simulation::initialMixing
