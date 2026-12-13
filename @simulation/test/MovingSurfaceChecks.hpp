#pragma once
#include "SimulationTestSupport.hpp"
#include "silicate-motion/fn/SurfaceMotion.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::simulation::test {

inline void checkSweptVolume(int& failures) {
    motion::Transport transport;
    std::array<world::MaterialPortion, 2> stock{};
    for (auto& owner : stock) {
        auto& cell = transport.cells.emplace_back();
        owner.balance = *world::makeBalance(20., 400.);
        cell.stock = {&owner, 1};
        cell.mass = 20.;
        cell.density = 2.;
        cell.impedance = 4.;
        cell.viscosity = 1.;
    }
    auto& left = transport.cells[0];
    auto& right = transport.cells[1];
    const auto sweep = [&](double volume) {
        return motion::transportAcross(transport, left, right, {1., 0., 0.}, 1., 1., 30., 0., volume);
    };
    requireSimulationCondition(failures,
                               sweep(3.) && world::massKilograms(left.change) == 6. &&
                                   world::internalEnergyJoules(left.change) == 120. && sweep(-3.) &&
                                   left.change == world::MaterialBalance{} && right.change == world::MaterialBalance{},
                               "A wall sweeping stationary matter and returning restores both exact balances");
    left.velocity = right.velocity = {2., 0., 0.};
    requireSimulationCondition(failures,
                               sweep(2.) && !left.change.mass && !right.change.mass &&
                                   world::internalEnergyJoules(right.change) == 60. &&
                                   world::internalEnergyJoules(left.change) == -60.,
                               "A co-moving face transports no mass but still performs pressure work");
    left.change = right.change = {};
    right.density = 3.;
    stock[1].balance = *world::makeBalance(20., 200.);
    requireSimulationCondition(failures,
                               sweep(3.) && world::massKilograms(right.change) == -3. &&
                                   world::internalEnergyJoules(right.change) == 24.,
                               "An overtaking face reverses the donor without reversing pressure work");
}

// Constant density and unit normal speed on either side of a panel seam.
// Compare every outgoing/incoming strip against its analytical area without
// using the walker's cut list. The outer strip alone sees a gas impulse.
inline void checkLayerCrossings(int& failures, unsigned width) {
    constexpr double radius = 1000.;
    const auto grid =
        world::buildWorldGrid(width, std::array{900., 970., 980., 990., radius, 1010., 1020., 1030., 1100.}, radius);
    auto inventory = std::make_shared<world::MaterialInventory>();
    inventory->grid = grid;
    const auto count = grid->totalCellCount;
    inventory->surfaceDisplacementsMeters.resize(count);
    planet::PlanetMaterials materials{};
    materials.inventory = inventory;
    materials.atmosphere.columns.resize(count);
    auto& layers = materials.magmaOcean.layers;
    layers.resize(4);
    for (unsigned depth = 0; depth < 4; ++depth) {
        auto& layer = layers[depth];
        layer.radialIndex = grid->transitionIntervals + 3 - depth;
        layer.shell.outerRadiusMeters = grid->sphericalRadiiMeters[4 - depth];
        layer.shell.innerRadiusMeters = grid->sphericalRadiiMeters[3 - depth];
        layer.shell.sampleRadiusMeters =
            interior::radialCentroidMeters(layer.shell.outerRadiusMeters, layer.shell.innerRadiusMeters);
    }
    const auto profile = motion::referenceProfile(materials);
    const auto sides = motion::panelSides(*grid, layers.front());
    const auto seam = std::ranges::find_if(sides, [&](const auto& side) {
        return side.left / (width * width) != side.right / (width * width);
    });
    requireSimulationCondition(failures, seam != sides.end(), "A shared wall across two panels");
    if (seam == sides.end()) {
        return;
    }
    std::vector<world::MaterialPortion> stock(count * layers.size());
    for (double shift : {0., 10., 20., 25., -25., -20., -10., 0.}) {
        motion::Transport transport;
        transport.cells.resize(stock.size());
        for (auto column : {seam->left, seam->right}) {
            const double elevation = column == seam->left ? shift : -shift;
            inventory->surfaceDisplacementsMeters[column] = elevation;
            materials.atmosphere.columns[column].surfacePressurePascals = 2.;
            double sum = 0.;
            for (const auto& layer : layers) {
                const auto root = world::columnAddress(*grid, layer.radialIndex, column);
                const auto index = (layers.front().radialIndex - layer.radialIndex) * count + column;
                auto& cell = transport.cells[index];
                stock[index].balance = *world::makeBalance(1.e7, 0.);
                cell.stock = {&stock[index], 1};
                cell.mass = 1.e7;
                cell.density = cell.impedance = cell.viscosity = 1.;
                cell.velocity = seam->normal;
                cell.innerRadius =
                    layer.shell.innerRadiusMeters + world::radialDisplacementMeters(*inventory, root, false);
                cell.outerRadius =
                    layer.shell.outerRadiusMeters + world::radialDisplacementMeters(*inventory, root, true);
                sum += world::volumeCubicMeters(*grid, root) + world::surfaceVolumeChangeCubicMeters(*inventory, root);
                requireSimulationCondition(failures, cell.outerRadius - cell.innerRadius >= 5.,
                                           "At least half a layer survives either crossing");
            }
            const double volume = grid->cellAreasSquareMeters[column] / (3. * radius * radius) *
                                  (std::pow(radius + elevation, 3) - std::pow(900., 3));
            requireSimulationNear(failures, "Whole displaced column", sum, volume, volume * 2.e-14, "m^3");
        }
        requireSimulationCondition(failures, motion::surfaceSide(materials, transport, *seam, profile, 1.),
                                   "Walk both radial profiles once");
        world::MaterialBalance total{};
        for (auto column : {seam->left, seam->right}) {
            for (auto index = column; index < stock.size(); index += count) {
                const auto& cell = transport.cells[index];
                const double high = std::min(radius - std::abs(shift), cell.outerRadius);
                const double area = seam->areaPerSquaredRadiusDifference *
                                    std::max(0., high * high - cell.innerRadius * cell.innerRadius);
                requireSimulationNear(failures, "Only wet overlap transfers mass", world::massKilograms(cell.change),
                                      (column == seam->left ? -area : area), 1.e-9, "kg");
                requireSimulationCondition(failures, motion::postChange(total, cell.change), "Sum both sides");
            }
        }
        requireSimulationCondition(failures, total.mass == 0 && total.internalEnergy == 0,
                                   "Exact totals across panel seam");
        const auto impulse = world::computeDotProduct(seam->normal, world::momentumKilogramMetersPerSecond(total));
        requireSimulationNear(failures, "Only the exposed strip feels the gas", impulse,
                              -2. * 4. * radius * shift * seam->areaPerSquaredRadiusDifference, 1.e-9, "kg m/s");
    }
}
} // namespace derivean::simulation::test
