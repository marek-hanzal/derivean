#pragma once
#include "SimulationTestSupport.hpp"
#include "silicate-motion/fn/ApplyTransport.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-motion/fn/PressureVolumes.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-strata/fn/Strata.hpp"
#include "world-volume/fn/Volume.hpp"
#include <cmath>

namespace derivean::simulation::test::separated {

inline void checkRemainders(int& failures) {
    motion::Transport transport;
    transport.cells.resize(2);
    std::array<world::MaterialPortion, 2> owners{};
    for (unsigned index : {0u, 1u}) {
        auto& cell = transport.cells[index];
        cell.address.block = index;
        cell.density = cell.viscosity = cell.impedance = cell.mass = 1.;
        cell.stock = {&owners[index], 1};
        owners[index].balance = world::makeBalance(1., 1., {1., 0., 0.}).value();
    }
    const double half = std::ldexp(.5, -world::massFractionBits);
    const auto sweep = [&](double signedVolume) {
        return motion::transportAcross(transport, transport.cells[0], transport.cells[1], {1., 0., 0.}, 1., 1., 0., 0.,
                                       signedVolume);
    };
    auto& batch = transport.batches.front();
    requireSimulationCondition(
        failures, sweep(half) && sweep(-half) && batch.massResiduals.size() == 2 && batch.deliveries.empty(),
        "Opposite unresolved face transfers retain independent half counts");
    requireSimulationCondition(failures,
                               sweep(half) && sweep(-half) && batch.massResiduals.empty() &&
                                   batch.deliveries.size() == 2 && batch.deliveries[0].portion.balance.mass == 1 &&
                                   batch.deliveries[1].portion.balance.mass == 1 && !transport.cells[0].change.mass,
                               "Release both mass quanta, even at zero net flow");
}

inline void checkRoundTrip(int& failures, unsigned width) {
    const auto grid = world::buildWorldGrid(width, std::array{1., 2., 3., 4.}, 3.);
    chemistry::ElementMasses first{}, second{};
    first[chemistry::oxygen] = 1.;
    second[chemistry::silicon] = 1.;
    auto inventory = magma::silicateInventory(grid, first, std::array<chemistry::ElementMasses, 1>{second}).value();
    const auto reference = magma::silicateAtPressure(1.e9, 3500.).value();
    const auto count = grid->totalCellCount;
    magma::MagmaOcean ocean{};
    for (unsigned depth : {0u, 1u}) {
        auto& layer = ocean.layers.emplace_back();
        layer.radialIndex = grid->transitionIntervals + 1 - depth;
        layer.cells.resize(count);
        for (unsigned column = 0; column < count; ++column) {
            auto& cell = layer.cells[column];
            cell.pressurePascals = reference.pressurePascals;
            cell.temperatureKelvin = reference.temperatureKelvin;
            cell.bulkDensityKilogramsPerCubicMeter = reference.densityKilogramsPerCubicMeter;
            const auto root = world::columnAddress(*grid, layer.radialIndex, column);
            const double mass = world::volumeCubicMeters(*grid, root) * cell.bulkDensityKilogramsPerCubicMeter;
            const auto balance = world::makeBalance(mass, mass * reference.internalEnergyJoulesPerKilogram).value();
            const world::MaterialContribution initial{magma::retainedSilicateIdentity(), {balance, depth, 0, root}};
            if (!world::assignMaterial(inventory, root, std::array{initial})) {
                requireSimulationCondition(failures, false, "Assemble the two closed spherical shells");
                return;
            }
        }
    }
    const auto outer = world::columnAddress(*grid, ocean.layers[0].radialIndex, 0);
    const auto inner = world::columnAddress(*grid, ocean.layers[1].radialIndex, 0);
    const auto original = world::materialAt(inventory, outer).portions.front();
    const auto neighbor = world::materialAt(inventory, inner).portions.front();
    const double halfExchange = world::volumeCubicMeters(*grid, inner) / 8.;
    const auto exchange = [&](double swept) {
        motion::Transport transport;
        transport.cells.reserve(2 * count);
        for (const auto& layer : ocean.layers) {
            for (unsigned column = 0; column < count; ++column) {
                auto& cell = transport.cells.emplace_back();
                cell.address = world::columnAddress(*grid, layer.radialIndex, column);
                cell.plane = &world::writableBlock(inventory, cell.address);
                const auto& range = cell.plane->ranges[column % (width * width)];
                cell.stock = std::span(cell.plane->portions).subspan(range.first, range.count);
                for (const auto& portion : cell.stock) {
                    if (!world::postChange(cell.initial, portion.balance)) {
                        return false;
                    }
                }
                cell.mass = world::massKilograms(cell.initial);
                cell.density = reference.densityKilogramsPerCubicMeter;
                cell.impedance = cell.viscosity = 1.;
            }
        }
        auto& left = transport.cells.front();
        auto& right = transport.cells[count];
        double work = 0.;
        // Equal counterflow through two subfaces at rest. Each donor must
        // supply its own stock even though the net conservative change is zero.
        for (double volume : {swept, -swept}) {
            if (!motion::transportAcross(transport, left, right, {1., 0., 0.}, 1., 1., 1.e9, 0., volume)) {
                return false;
            }
        }
        return !left.change.mass && !right.change.mass && motion::applyTransport(transport, inventory, work) && !work &&
               motion::pressureVolumes(inventory, ocean);
    };
    const bool outward = exchange(halfExchange);
    if (!outward || !exchange(halfExchange)) {
        requireSimulationCondition(failures, false, "Admit conservative opposing strips");
        return;
    }
    // The second exchange returns each incoming front to its own host.
    const auto restored = [&](const auto& root, const auto& expected) {
        const auto view = world::materialAt(inventory, root);
        const auto& owner = view.portions.front();
        return view.state == world::MaterialState::Single && owner.balance == expected.balance &&
               owner.identifier == expected.identifier && owner.composition == expected.composition &&
               owner.originEvent == expected.originEvent && owner.origin == expected.origin;
    };
    requireSimulationCondition(failures, restored(outer, original) && restored(inner, neighbor),
                               "Round trip restores both exact owners, energy, mass, momentum and zero front width");
    for (unsigned repeat = 0; repeat < 8; ++repeat) {
        if (!exchange(halfExchange)) {
            requireSimulationCondition(failures, false, "Repeat the closed interface crossing");
            return;
        }
        const auto view = world::materialAt(inventory, outer);
        const auto layers = world::materialStrata(view);
        if (!layers || layers->size() != 2 || view.portions[1].origin != inner ||
            view.portions[1].composition != neighbor.composition ||
            view.portions[0].composition != original.composition) {
            requireSimulationCondition(failures, false, "Counterflow must retain two distinct roots without mixing");
            return;
        }
        // The inner shell spans [1,2], so the transferred volume is
        // solidAngle * (2^3-1^3) / 24. The receiving shell starts at 2 m.
        const double cut = std::cbrt(8. + 7. / 8.);
        requireSimulationNear(failures, "Closed interface position", layers->front().bounds.upper[2], cut, 1.e-13, "m");
        requireSimulationNear(failures, "Closed interface width",
                              layers->front().bounds.upper[2] - layers->front().bounds.lower[2], cut - 2., 1.e-13, "m");
        if (!exchange(halfExchange) || !restored(outer, original) || !restored(inner, neighbor)) {
            requireSimulationCondition(failures, false, "No extra stock after repeated advection and reversal");
            return;
        }
    }
}

// Independent positive control. Crank (1975), eq. 2.14. A passive tracer
// diffusing from a half-space occupies the same support as its carrier.
inline void checkDiffusion(int& failures) {
    const auto grid = world::buildWorldGrid(3, std::array{1., 2., 3.}, 2.);
    chemistry::ElementMasses first{}, second{};
    first[chemistry::oxygen] = 1.;
    second[chemistry::silicon] = 1.;
    auto inventory = magma::silicateInventory(grid, first, std::array<chemistry::ElementMasses, 1>{second}).value();
    const world::VolumeAddress root{0, {1, 1, grid->transitionIntervals}};
    const world::VolumeAddress source{0, {0, 1, grid->transitionIntervals}};
    const auto profile = [](double position) {
        return .5 * std::erfc(position);
    };
    const auto incoming = world::makeBalance(profile(1.), 100. * profile(1.)).value();
    auto retained = world::makeBalance(1., 100.).value();
    const auto& identity = magma::retainedSilicateIdentity();
    const auto assigned =
        world::postChange(retained, incoming, true) &&
        world::assignMaterial(inventory, root,
                              std::array{world::MaterialContribution{identity, {retained, 0, 0, root}},
                                         world::MaterialContribution{identity, {incoming, 1, 0, source}}},
                              true);
    const auto sample = world::materialAtPoint(inventory, {1.5, 0., 0.});
    requireSimulationCondition(failures,
                               assigned && sample.state == world::MaterialState::Mixture && sample.owners.size() == 2,
                               "A prescribed diffusion profile has two simultaneous occupants");
    requireSimulationNear(failures, "Tracer at one diffusion length", world::massKilograms(incoming),
                          .07864960352514257, 1.e-15, "kg");
}
} // namespace derivean::simulation::test::separated
