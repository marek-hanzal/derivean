#pragma once
#include "SimulationTestSupport.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

namespace derivean::simulation::test::spatial {
using namespace world;
constexpr std::array axes{Vector3Double{1, 0, 0}, Vector3Double{0, 1, 0}, Vector3Double{0, 0, 1}};
constexpr VolumeAddress middle{centerBlock, {1, 1, 1}};
constexpr double radius = 6000000.;

inline MaterialInventory stock(unsigned width = 3) {
    auto grid = buildWorldGrid(width, std::array{radius / 2, radius, radius * 1.1}, radius);
    return makeInventory(grid, {{{"silicate", 1}, "solid"}, {{"steam", 1}, "gas"}}, {{{{"oxygen", 1.}}}}, {"assembly"})
        .value();
}

inline MaterialContribution portion(VolumeAddress owner, double mass = 1., double energy = 1., bool gas = false) {
    return {{gas ? "steam" : "silicate", 1}, {makeBalance(mass, energy).value(), 0, 0, owner}};
}

inline double areaOf(const MaterialSample& sample) {
    double sum = 0.;
    for (auto& contact : sample.contacts) {
        sum += contact.areaSquareMeters;
    }
    return sum;
}

inline bool fillRoots(MaterialInventory& inventory, const MetricCube& cube) {
    auto roots = intersectCube(*inventory.grid, {}, cube);
    if (!roots) {
        return false;
    }
    for (const auto& part : roots->parts) {
        if (!assignMaterial(inventory, part.address, std::array{portion(part.address)})) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::simulation::test::spatial
