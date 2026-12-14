#pragma once
#include "gravity-scaling/CubeQuadrature.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <map>

namespace derivean::simulation::test::gravityScaling {
struct CubeResult {
    Vector3Double centerMeters;
    double massKilograms{};
    Vector3Double forceNewtons;
    Vector3Double torqueNewtonMeters;
};

struct CubeReference {
    std::vector<CubeResult> cubes;
    double energyJoules{};
    gravity::GravitySample probe{};
};

// Use only the original and exchanged frames. Inventory validation already excludes overlapping interiors.
inline CubeReference cubeReference(const world::MaterialFields& fields, double widthMeters, unsigned panels) {
    constexpr double gravitation = 6.67430e-11;
    const auto nodes = integrationNodes(panels);
    if (fields.extents.empty() || fields.extents.size() % 6 != 0 || fields.components.size() != fields.extents.size()) {
        throw std::invalid_argument("Expected six single-component tetrahedra per cube");
    }
    CubeReference result;
    for (std::size_t first = 0; first < fields.extents.size(); first += 6) {
        const auto& corners = fields.extents[first].cornersMeters;
        const auto center = scaleVector(addVectors(corners.front(), corners.back()), 0.5);
        double massKilograms = 0;
        for (std::size_t point = first; point < first + 6; ++point) {
            const double kilograms = fields.components.at(point).kilograms;
            if (std::abs(kilograms / fields.components[first].kilograms - 1) > 1e-12) {
                throw std::runtime_error("Cube reference requires equal tetrahedron masses");
            }
            const auto& extent = fields.extents.at(point);
            const auto& [origin, firstCorner, secondCorner, opposite] = extent.cornersMeters;
            const double determinant = computeDotProduct(
                computeCrossProduct(subtractVectors(firstCorner, origin), subtractVectors(secondCorner, origin)),
                subtractVectors(opposite, origin));
            if (std::abs(determinant / (widthMeters * widthMeters * widthMeters) - 1) > 1e-12) {
                throw std::runtime_error("Inconsistent cube partition or orientation");
            }
            for (auto corner : extent.cornersMeters) {
                const auto [horizontal, vertical, depth] = subtractVectors(corner, center);
                for (double coordinate : {horizontal, vertical, depth}) {
                    if (std::abs(std::abs(coordinate) / widthMeters - 0.5) > 1e-12) {
                        throw std::runtime_error("Cube reference requires axis-aligned cubes");
                    }
                }
            }
            massKilograms += kilograms;
        }
        result.cubes.push_back({center, massKilograms, {}, {}});
        const auto offset = scaleVector(subtractVectors(center, probeMeters), 1 / widthMeters);
        KernelMean probe;
        integrateUnitCube(nodes, [&](double firstCoordinate, double secondCoordinate, double thirdCoordinate,
                                     double weight) {
            sample(probe, addVectors(offset, {firstCoordinate - 0.5, secondCoordinate - 0.5, thirdCoordinate - 0.5}),
                   weight);
        });
        const double scale = gravitation * massKilograms / widthMeters;
        result.probe.potentialJoulesPerKilogram -= scale * probe.inverseDistance;
        auto& acceleration = result.probe.accelerationMetersPerSecondSquared;
        acceleration = addVectors(acceleration, scaleVector(probe.attraction, scale / widthMeters));
    }

    // Reflection reuses only the dimensionless integral, never a mass or a production result.
    std::map<Offset, KernelMean> means;
    world::CompensatedSum energy;
    for (auto& first : result.cubes) {
        for (const auto& second : result.cubes) {
            const auto displacement = subtractVectors(second.centerMeters, first.centerMeters);
            const auto distance = [=](double coordinate) {
                return static_cast<int>(std::round(std::abs(coordinate) / widthMeters));
            };
            const auto [horizontal, vertical, depth] = displacement;
            const Offset separation{distance(horizontal), distance(vertical), distance(depth)};
            auto [entry, inserted] = means.try_emplace(separation);
            if (inserted) {
                entry->second = differenceMean(separation, nodes);
            }
            const auto& mean = entry->second;
            const double scale = gravitation * first.massKilograms * second.massKilograms / widthMeters;
            accumulate(energy, -0.5 * scale * mean.inverseDistance);
            const auto reflected = [](double attraction, double coordinate) {
                return coordinate == 0 ? 0.0 : std::copysign(attraction, coordinate);
            };
            const auto [attractionX, attractionY, attractionZ] = mean.attraction;
            const Vector3Double attraction{reflected(attractionX, horizontal), reflected(attractionY, vertical),
                                           reflected(attractionZ, depth)};
            const auto force = scaleVector(attraction, scale / widthMeters);
            first.forceNewtons = addVectors(first.forceNewtons, force);
            first.torqueNewtonMeters =
                addVectors(first.torqueNewtonMeters, scaleVector(computeCrossProduct(displacement, force), 0.5));
        }
    }
    result.energyJoules = combined(energy);
    return result;
}
} // namespace derivean::simulation::test::gravityScaling
