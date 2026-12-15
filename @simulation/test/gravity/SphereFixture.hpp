#pragma once
#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <expected>
#include <format>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace derivean::simulation::test::gravitySpheres {
using Triangle = std::array<world::Vector3Double, 3>;

enum class Shape { solid, shell };
enum class Configuration { alongX, alongY, movePositiveOnly };

inline constexpr double offsetMeters = 1'000'000.0;
inline constexpr world::Vector3Double probeMeters{offsetMeters, offsetMeters, 0.0};
inline constexpr double ironPressurePascals = 1.0e9;
inline constexpr double ironTemperatureKelvin = 2100.0;

template <typename Result> Result checked(std::expected<Result, std::string> result, const std::string& inputs) {
    if (!result) {
        throw std::runtime_error(std::format("{} failed with {}", inputs, result.error()));
    }
    return std::move(*result);
}

inline std::optional<double> directionErrorRadians(world::Vector3Double actual, world::Vector3Double expected) {
    const double actualLength = world::computeVectorLength(actual);
    const double expectedLength = world::computeVectorLength(expected);
    if (!(actualLength > 0.0) || !(expectedLength > 0.0) || !std::isfinite(actualLength) ||
        !std::isfinite(expectedLength)) {
        return std::nullopt;
    }
    const auto first = world::scaleVector(actual, 1.0 / actualLength);
    const auto second = world::scaleVector(expected, 1.0 / expectedLength);
    return std::atan2(world::computeVectorLength(world::computeCrossProduct(first, second)),
                      world::computeDotProduct(first, second));
}

inline void checkDirection(int& failures, const std::string& inputs, world::Vector3Double actual,
                           world::Vector3Double expected, double angleTolerance) {
    const auto angle = directionErrorRadians(actual, expected);
    if (!angle) {
        requireSimulationCondition(
            failures, false,
            std::format("{} | direction requires two nonzero finite accelerations, actual {} m/s^2, expected {} m/s^2",
                        inputs, world::computeVectorLength(actual), world::computeVectorLength(expected))
                .c_str());
        return;
    }
    requireSimulationNear(failures, inputs.c_str(), *angle, 0.0, angleTolerance, "rad");
}

// Cyclic permutations of (0, +-1, +-phi) have squared edge length 4. Every other pair is farther apart.
inline std::vector<Triangle> unitSurface(unsigned refinement) {
    std::vector<world::Vector3Double> vertices;
    for (double shortCoordinate : {-1.0, 1.0}) {
        for (double longCoordinate : {-std::numbers::phi, std::numbers::phi}) {
            vertices.push_back({0.0, shortCoordinate, longCoordinate});
            vertices.push_back({longCoordinate, 0.0, shortCoordinate});
            vertices.push_back({shortCoordinate, longCoordinate, 0.0});
        }
    }
    const auto adjacent = [](auto first, auto second) {
        return world::computeVectorLengthSquared(world::subtractVectors(first, second)) < 5.0;
    };
    std::vector<Triangle> surface;
    for (std::size_t first = 0; first < vertices.size(); ++first) {
        for (std::size_t second = first + 1; second < vertices.size(); ++second) {
            for (std::size_t third = second + 1; third < vertices.size(); ++third) {
                if (adjacent(vertices[first], vertices[second]) && adjacent(vertices[second], vertices[third]) &&
                    adjacent(vertices[third], vertices[first])) {
                    surface.push_back({world::normalizeVector(vertices[first]),
                                       world::normalizeVector(vertices[second]),
                                       world::normalizeVector(vertices[third])});
                }
            }
        }
    }
    for (unsigned level = 0; level < refinement; ++level) {
        std::vector<Triangle> children;
        children.reserve(4 * surface.size());
        for (auto [first, second, third] : surface) {
            const auto firstSecond = world::normalizeVector(world::addVectors(first, second));
            const auto secondThird = world::normalizeVector(world::addVectors(second, third));
            const auto thirdFirst = world::normalizeVector(world::addVectors(third, first));
            children.push_back({first, firstSecond, thirdFirst});
            children.push_back({second, secondThird, firstSecond});
            children.push_back({third, thirdFirst, secondThird});
            children.push_back({firstSecond, secondThird, thirdFirst});
        }
        surface.swap(children);
    }
    return surface;
}

inline std::vector<world::MaterialVolume> sphereVolumes(double radiusMeters, unsigned refinement, Shape shape) {
    auto surface = unitSurface(refinement);
    world::CompensatedSum volume;
    for (const auto& face : surface) {
        world::accumulate(volume,
                          world::materialVolumeCubicMeters({{world::Vector3Double{}, face[0], face[1], face[2]}}));
    }
    // Equal-volume radius preserves density when angular resolution changes.
    const double scaleMeters = radiusMeters * std::cbrt(4.0 * std::numbers::pi / (3.0 * world::combined(volume)));
    std::vector<world::MaterialVolume> volumes;
    volumes.reserve(surface.size() * (shape == Shape::solid ? 1U : 3U));
    for (auto& face : surface) {
        std::ranges::sort(face, {}, [](world::Vector3Double corner) {
            return std::tuple{corner.coordinateX, corner.coordinateY, corner.coordinateZ};
        });
        for (auto& corner : face) {
            corner = world::scaleVector(corner, scaleMeters);
        }
        const auto [first, second, third] = face;
        if (shape == Shape::solid) {
            volumes.push_back({{world::Vector3Double{}, first, second, third}});
        } else {
            const auto innerFirst = world::scaleVector(first, 0.5);
            const auto innerSecond = world::scaleVector(second, 0.5);
            const auto innerThird = world::scaleVector(third, 0.5);
            volumes.push_back({{innerFirst, innerSecond, innerThird, first}});
            volumes.push_back({{innerSecond, innerThird, first, second}});
            volumes.push_back({{innerThird, first, second, third}});
        }
    }
    return volumes;
}

inline world::SpatialLayout sphereLayout() {
    constexpr double limitMeters = 2.0 * offsetMeters;
    return {{{-limitMeters, -limitMeters, -limitMeters}, {limitMeters, limitMeters, limitMeters}},
            offsetMeters / 2.0,
            1'000'000};
}

inline std::vector<world::MaterialPointInput> ironSpheres(Configuration configuration, unsigned refinement = 0) {
    const auto iron = thermodynamics::evaluateAtPressureAndTemperature(
        std::array{world::ComponentMass{thermodynamics::ironComponent, 1.0}}, std::array{thermodynamics::ironLaw()},
        ironPressurePascals, ironTemperatureKelvin);
    if (!iron) {
        throw std::runtime_error("Iron sphere inventory: " + iron.error().reason);
    }
    const auto volumes = sphereVolumes(offsetMeters / 2.0, refinement, Shape::solid);
    std::vector<world::MaterialPointInput> points;
    points.reserve(2 * volumes.size());
    for (double sign : {-1.0, 1.0}) {
        for (auto extent : volumes) {
            for (auto& corner : extent.cornersMeters) {
                corner.coordinateX += sign * offsetMeters;
            }
            const double massKilograms = iron->densityKilogramsPerCubicMeter * world::materialVolumeCubicMeters(extent);
            if (configuration == Configuration::alongY ||
                (configuration == Configuration::movePositiveOnly && sign > 0.0)) {
                for (auto& corner : extent.cornersMeters) {
                    corner = {-corner.coordinateY, corner.coordinateX, corner.coordinateZ};
                }
            }
            points.push_back({extent,
                              {{thermodynamics::ironComponent, massKilograms}},
                              massKilograms * iron->internalEnergyJoules,
                              {}});
        }
    }
    return points;
}

inline world::MaterialPointInput makeTetrahedronPoint(world::Vector3Double centerMeters, double edgeMeters,
                                                      double massKilograms) {
    const double quarter = 0.25 * edgeMeters;
    const world::Vector3Double origin{centerMeters.coordinateX - quarter, centerMeters.coordinateY - quarter,
                                      centerMeters.coordinateZ - quarter};
    const world::MaterialVolume extent{{origin,
                                        {origin.coordinateX + edgeMeters, origin.coordinateY, origin.coordinateZ},
                                        {origin.coordinateX, origin.coordinateY + edgeMeters, origin.coordinateZ},
                                        {origin.coordinateX, origin.coordinateY, origin.coordinateZ + edgeMeters}}};
    return {extent, {{1, massKilograms}}, 0.0, {}};
}

inline gravity::GravityView assemblePoints(std::span<const world::MaterialPointInput> points) {
    auto fields = world::assembleMaterialFields(points, 1);
    if (!fields) {
        throw std::runtime_error("assembleMaterialFields failed: " + fields.error());
    }
    auto field = gravity::assembleGravityField(*fields);
    if (!field) {
        throw std::runtime_error("assembleGravityField failed: " + field.error());
    }
    return std::move(*field);
}
} // namespace derivean::simulation::test::gravitySpheres
