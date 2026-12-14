#pragma once
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <array>
#include <numbers>
#include <tuple>
#include <vector>

namespace derivean::simulation::test::gravitySpheres {
using Triangle = std::array<world::Vector3Double, 3>;

// Cyclic permutations of (0, ±1, ±φ) have squared edge length 4. Every other pair is farther apart.
inline std::vector<Triangle> unitSurface(unsigned refinement) {
    std::vector<world::Vector3Double> vertices;
    for (double shortCoordinate : {-1.0, 1.0}) {
        for (double longCoordinate : {-std::numbers::phi, std::numbers::phi}) {
            vertices.push_back({0, shortCoordinate, longCoordinate});
            vertices.push_back({longCoordinate, 0, shortCoordinate});
            vertices.push_back({shortCoordinate, longCoordinate, 0});
        }
    }
    const auto adjacent = [](auto first, auto second) {
        return computeVectorLengthSquared(subtractVectors(first, second)) < 5;
    };
    std::vector<Triangle> surface;
    for (std::size_t first = 0; first < vertices.size(); ++first) {
        for (std::size_t second = first + 1; second < vertices.size(); ++second) {
            for (std::size_t third = second + 1; third < vertices.size(); ++third) {
                if (adjacent(vertices[first], vertices[second]) && adjacent(vertices[second], vertices[third]) &&
                    adjacent(vertices[third], vertices[first])) {
                    surface.push_back({normalizeVector(vertices[first]), normalizeVector(vertices[second]),
                                       normalizeVector(vertices[third])});
                }
            }
        }
    }
    for (unsigned level = 0; level < refinement; ++level) {
        std::vector<Triangle> children;
        children.reserve(4 * surface.size());
        for (auto [first, second, third] : surface) {
            const auto firstSecond = normalizeVector(addVectors(first, second));
            const auto secondThird = normalizeVector(addVectors(second, third));
            const auto thirdFirst = normalizeVector(addVectors(third, first));
            children.push_back({first, firstSecond, thirdFirst});
            children.push_back({second, secondThird, firstSecond});
            children.push_back({third, thirdFirst, secondThird});
            children.push_back({firstSecond, secondThird, thirdFirst});
        }
        surface.swap(children);
    }
    return surface;
}

enum class Shape { solid, shell };

inline std::vector<world::MaterialVolume> sphereVolumes(double radiusMeters, unsigned refinement, Shape shape) {
    auto surface = unitSurface(refinement);
    world::CompensatedSum volume;
    for (const auto& face : surface) {
        world::accumulate(volume,
                          world::materialVolumeCubicMeters({{world::Vector3Double{}, face[0], face[1], face[2]}}));
    }
    // Equal-volume radius. Preserve the density when the angular resolution changes.
    const double scaleMeters = radiusMeters * std::cbrt(4 * std::numbers::pi / (3 * combined(volume)));
    std::vector<world::MaterialVolume> volumes;
    volumes.reserve(surface.size() * (shape == Shape::solid ? 1 : 3));
    for (auto& face : surface) {
        // The global order gives the same diagonal on each shared radial wall (docs/matter.md).
        std::ranges::sort(face, {}, [](world::Vector3Double corner) {
            return std::tuple{corner.coordinateX, corner.coordinateY, corner.coordinateZ};
        });
        for (auto& corner : face) {
            corner = scaleVector(corner, scaleMeters);
        }
        const auto [first, second, third] = face;
        if (shape == Shape::solid) {
            volumes.push_back({{world::Vector3Double{}, first, second, third}});
        } else {
            const auto innerFirst = scaleVector(first, 0.5);
            const auto innerSecond = scaleVector(second, 0.5);
            const auto innerThird = scaleVector(third, 0.5);
            volumes.push_back({{innerFirst, innerSecond, innerThird, first}});
            volumes.push_back({{innerSecond, innerThird, first, second}});
            volumes.push_back({{innerThird, first, second, third}});
        }
    }
    return volumes;
}
} // namespace derivean::simulation::test::gravitySpheres
