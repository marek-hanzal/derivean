#include "SimulationTestSupport.hpp"
#include "gravity-graph/fn/GravityGraph.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <format>
#include <stdexcept>

namespace derivean::simulation::test::gravityInteraction {
namespace {
auto integrate(const std::vector<world::MaterialPointInput>& points, double widthMeters) {
    const double upper = 2 * widthMeters;
    const world::SpatialLayout layout{
        {{-widthMeters, -widthMeters, -widthMeters}, {upper, upper, upper}}, widthMeters, 128};
    const auto inventory = world::makeMatterView(points, 9, layout);
    if (!inventory) {
        throw std::runtime_error(inventory.error());
    }
    const auto field = gravity::assembleGravityField((*inventory)->fields);
    if (!field) {
        throw std::runtime_error(field.error());
    }
    const auto [mechanics, decision] = gravity::binding::integrate({(*inventory)->fields}, {*field});
    if (!mechanics.value) {
        throw std::runtime_error(decision.value.reason);
    }
    return mechanics.value;
}

void checkDistantForce(int& failures, double distanceMeters, double massKilograms) {
    const world::MaterialVolume first{{world::Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    auto second = first;
    for (auto& vertex : second.cornersMeters) {
        vertex.coordinateX += distanceMeters;
    }
    const auto system =
        integrate({{first, {{1, massKilograms}}, 0, {}}, {second, {{1, massKilograms}}, 0, {}}}, distanceMeters);
    // Identical translated simplexes have zero dipole. Shape effects start at order (1 m / distance)^2.
    const double force = 6.67430e-11 * massKilograms * massKilograms / (distanceMeters * distanceMeters);
    const double acceleration = force / massKilograms;
    for (std::size_t index : {0, 1}) {
        const auto description =
            std::format("Unit simplex {}, each {} kg, X separation {} m", index, massKilograms, distanceMeters);
        const auto& volume = system->volumes.at(index);
        const double direction = index == 0 ? 1 : -1;
        requireSimulationNear(failures, description.c_str(), volume.forceNewtons.coordinateX, direction * force,
                              1e-12 * force, "N");
        requireSimulationNear(failures, description.c_str(), volume.meanAccelerationMetersPerSecondSquared.coordinateX,
                              direction * acceleration, 1e-12 * acceleration, "m/s^2");
    }
}
} // namespace

void checkGravityRange(int& failures) {
    constexpr double massKilograms = 1.1540759194961918e-136;
    checkDistantForce(failures, 0x1p41, massKilograms);
    checkDistantForce(failures, 0x1p42, massKilograms);
    checkDistantForce(failures, 0x1p42, 0.75 * massKilograms);
    checkDistantForce(failures, 0x1p43, 2 * massKilograms);
}
} // namespace derivean::simulation::test::gravityInteraction
