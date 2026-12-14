#include "SimulationTestSupport.hpp"
#include "gravity-graph/fn/GravityGraph.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <format>
#include <numbers>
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

void checkSelfEnergy(int& failures) {
    // DirectGravity inverse-distance quadrature at orders 64 through 512. See docs/gravity-interaction.md.
    constexpr std::array heights{1.5, 1.51505, 1.51506};
    constexpr std::array referenceJoules{-6.55733395556375e-5, -6.54646047987168e-5, -6.54645325670074e-5};
    std::array order{0, 1, 2, 3};
    do {
        std::array<double, 3> energies{};
        const auto description =
            std::format("1000 kg skew tetrahedron, order {}{}{}{}", order[0], order[1], order[2], order[3]);
        for (std::size_t sample = 0; sample < heights.size(); ++sample) {
            const world::MaterialVolume source{
                {world::Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {-2, -1.875, heights[sample]}}};
            world::MaterialVolume volume{};
            for (std::size_t corner = 0; corner < 4; ++corner) {
                volume.cornersMeters[corner] = source.cornersMeters[order[corner]];
            }
            const auto system = integrate({{volume, {{1, 1000}}, 0, {}}}, 4);
            const auto& result = system->volumes.front();
            energies[sample] = system->potentialEnergyJoules;
            const auto inputs = std::format("{}, height {} m", description, heights[sample]);
            requireSimulationNear(failures, inputs.c_str(), energies[sample], referenceJoules[sample], 1e-16, "J");
            requireSimulationCondition(failures,
                                       result.selfEnergyJoules == energies[sample] &&
                                           result.forceNewtons == world::Vector3Double{} &&
                                           result.torqueAboutCentroidNewtonMeters == world::Vector3Double{},
                                       (inputs + ", isolated self energy and zero force and torque").c_str());
        }
        requireSimulationNear(failures, (description + ", height 1.51505 to 1.51506 m").c_str(),
                              energies[2] - energies[1], referenceJoules[2] - referenceJoules[1], 2e-16, "J");
    } while (std::ranges::next_permutation(order).found);
}

void checkThinWedge(int& failures) {
    constexpr double height = 0x1p-40;
    world::MaterialVolume wedge{{world::Vector3Double{}, {1, 0, 0}, {1, 1, 0}, {1, 1, height}}};
    // Projected density 6 y on 0 < y < x < 1. See the thin-limit bound in docs/gravity-interaction.md.
    const double diagonal = std::sqrt(2.0);
    const double limit = -0.15 * 6.67430e-11 * (2 * (diagonal - 1) + (10 + 5 * diagonal) * std::asinh(1.0));
    const double tolerance = 6.67430e-11 * (6 * std::numbers::pi * height + 1e-13);
    const auto original = integrate({{wedge, {{1, 1}}, 0, {}}}, 4);
    requireSimulationNear(failures, "1 kg wedge, height 2^-40 m, planar limit", original->potentialEnergyJoules, limit,
                          tolerance, "J");
    for (auto& vertex : wedge.cornersMeters) {
        const auto [first, second, third] = vertex;
        vertex = {first + 2 * second + 2 * third, 2 * first + second - 2 * third, -2 * first + 2 * second - third};
    }
    const auto turned = integrate({{wedge, {{1, 1}}, 0, {}}}, 4);
    requireSimulationNear(failures, "1 kg wedge, rotated and tripled, planar limit", turned->potentialEnergyJoules,
                          limit / 3, tolerance / 3, "J");
}
} // namespace

void checkGravityRange(int& failures) {
    constexpr double massKilograms = 1.1540759194961918e-136;
    checkDistantForce(failures, 0x1p41, massKilograms);
    checkDistantForce(failures, 0x1p42, massKilograms);
    checkDistantForce(failures, 0x1p42, 0.75 * massKilograms);
    checkDistantForce(failures, 0x1p43, 2 * massKilograms);
    checkSelfEnergy(failures);
    checkThinWedge(failures);
}
} // namespace derivean::simulation::test::gravityInteraction
