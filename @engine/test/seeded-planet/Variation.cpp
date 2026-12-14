#include "Study.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <array>
#include <cstdio>

namespace derivean::engine::test::seededStudy {
namespace {
struct Observation {
    world::Vector3Double center;
    double mass;
    double fraction;
};

double variance(std::span<const Observation> points, const std::string& band) {
    require(!points.empty(), "missing S08 depth band");
    world::CompensatedSum mass, iron;
    double minimum = 1;
    double maximum = 0;
    for (const auto& point : points) {
        world::accumulate(mass, point.mass);
        world::accumulate(iron, point.mass * point.fraction);
        minimum = std::min(minimum, point.fraction);
        maximum = std::max(maximum, point.fraction);
    }
    const double mean = world::combined(iron) / world::combined(mass);
    world::CompensatedSum deviations;
    for (const auto& point : points) {
        const double difference = point.fraction - mean;
        world::accumulate(deviations, point.mass * difference * difference);
    }
    const double result = world::combined(deviations) / world::combined(mass);
    std::printf("S08 %s | %zu points %.12g kg, Fe range [%.12g, %.12g], mean %.12g, variance %.12g\n", band.c_str(),
                points.size(), world::combined(mass), minimum, maximum, mean, result);
    require(std::sqrt(result) > 16 * epsilon,
            std::format("{} Fe variance {:.17g} unresolved at S07 rounding precision", band, result));
    return result;
}

struct DistanceBin {
    world::CompensatedSum pairWeight;
    world::CompensatedSum separation;
    world::CompensatedSum squaredDifference;
};

// For independent mass-weighted draws E[(x-y)^2] = 2 Var(x). Report how far apart the measured
// pairs must be to reach half that contrast. The bins depend on the mesh, never on the requested length.
double profile(std::span<const Observation> points, double radius, double globalVariance) {
    std::array<DistanceBin, 16> bins{};
    const double width = 2 * radius / bins.size();
    for (std::size_t index = 0; index < points.size(); ++index) {
        const auto& left = points[index];
        for (const auto& right : points.first(index)) {
            const double meters = world::computeVectorLength(world::subtractVectors(left.center, right.center));
            const double weight = left.mass * right.mass;
            const double difference = left.fraction - right.fraction;
            auto& bin = bins.at(static_cast<std::size_t>(meters / width));
            world::accumulate(bin.pairWeight, weight);
            world::accumulate(bin.separation, weight * meters);
            world::accumulate(bin.squaredDifference, weight * difference * difference);
        }
    }
    double previousMeters = 0;
    double previousContrast = 0;
    double closestContrast = 0;
    double lowerMeters = 0;
    double upperMeters = 0;
    double interpolated = 0;
    std::printf("S08 distance m / normalized squared Fe contrast |");
    for (const auto& bin : bins) {
        const auto weight = world::combined(bin.pairWeight);
        if (weight == 0) {
            continue;
        }
        const double meters = world::combined(bin.separation) / weight;
        const double contrast = world::combined(bin.squaredDifference) / (weight * 2 * globalVariance);
        std::printf(" %.9g/%.6g", meters, contrast);
        if (previousMeters == 0) {
            closestContrast = contrast;
        }
        if (upperMeters == 0 && contrast >= 0.5) {
            lowerMeters = previousMeters;
            upperMeters = meters;
            if (lowerMeters > 0) {
                interpolated =
                    std::lerp(lowerMeters, upperMeters, (0.5 - previousContrast) / (contrast - previousContrast));
            }
        }
        previousMeters = meters;
        previousContrast = contrast;
    }
    std::printf("\nS08 bin width %.12g m | ", width);
    require(upperMeters > 0, "missing measured S08 contrast length");
    if (lowerMeters > 0) {
        std::printf("first half contrast between %.12g and %.12g m, interpolated %.12g m\n", lowerMeters, upperMeters,
                    interpolated);
    } else {
        std::printf("half contrast already exceeded in first populated bin at %.12g m, crossing unresolved\n",
                    upperMeters);
    }
    return closestContrast;
}
} // namespace

double measureVariation(const Initialization& result) {
    const auto& matter = fields(result);
    std::vector<Observation> points;
    points.reserve(matter.extents.size());
    double radius = 0;
    std::size_t first = 0;
    for (std::size_t layer = 0; layer < result.shellCount; ++layer) {
        while (points.size() < matter.extents.size() && result.layerByPoint.at(points.size()) == layer) {
            const auto point = points.size();
            const auto& extent = matter.extents[point];
            for (const auto corner : extent.cornersMeters) {
                radius = std::max(radius, world::computeVectorLength(corner));
            }
            points.push_back({world::volumeCentroid(extent), result.mechanics.field->massesKilograms.at(point),
                              ironFraction(matter, point)});
        }
        variance(std::span(points).subspan(first), std::format("layer {}", layer));
        first = points.size();
    }
    require(points.size() == matter.extents.size(), "S08 unassigned points outside requested shells");
    const double global = variance(points, "whole planet");
    return profile(points, radius, global);
}
} // namespace derivean::engine::test::seededStudy
