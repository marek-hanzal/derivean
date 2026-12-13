#include "SimulationTestSupport.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "lava-transport/fn/AdvanceLava.hpp"
#include "magma-contact/fn/MagmaContacts.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "thermal-history/fn/ThermalAccounting.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-terrain/schema/Terrain.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using world::QuantityCount;
constexpr world::Vector3Double axis{0., 0., 1.};

QuantityCount transported(const planet::LavaPulse& pulse, std::size_t sector) {
    QuantityCount amount{};
    for (std::size_t ring = 0; ring < world::lavaRings; ++ring) {
        amount += pulse.stationMass[1 + ring * world::lavaSectors + sector];
    }
    return amount;
}

std::array<planet::LavaPulse, 2> erupt(int& failures, double slopeHeight) {
    const auto grid = world::buildWorldGrid(3, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    planet::FaultState faults;
    faults.markers.resize(grid->totalCellCount);
    faults.markers[3] = {.direction = axis,
                         .normal = {1., 0., 0.},
                         .response = {.openingMeters = 16., .verticalSlipMeters = 4., .fractured = true},
                         .lengthMeters = 64.,
                         .depthMeters = 8.,
                         .accumulatedSlipMeters = 4.,
                         .tensileFailure = true};
    planet::MantleWorkspace workspace;
    workspace.faults.strength.resize(grid->totalCellCount);
    for (auto& strength : workspace.faults.strength) {
        strength.tensileStrengthPascals = 1.e6;
    }
    auto network = std::make_shared<planet::MantleNetwork>();
    constexpr double density = 4000.;
    network->densityKilogramsPerCubicMeter = density;
    network->basalDensityKilogramsPerCubicMeter = 4500.;
    network->gravityMetersPerSecondSquared = 10.;
    planet::PlanetMaterials materials{};
    materials.network = network;
    auto inventory = std::make_shared<world::MaterialInventory>();
    inventory->grid = grid;
    materials.inventory = inventory;
    planet::SilicateColumnState columns;
    columns.conductivityWattsPerMeterKelvin = 4.;
    columns.basalDisplacementsMeters.resize(grid->totalCellCount);
    for (const auto direction : grid->cellDirections) {
        columns.heightMeters.push_back(slopeHeight * direction.coordinateY);
    }
    const auto batch = world::makeBalance(density * 40000., density * 40000. * 2.e6).value();
    columns.energyCounts.assign(grid->totalCellCount, 10 * batch.internalEnergy);
    planet::ThermalBudget budget{};
    planet::MantleFlow flow{};
    std::shared_ptr<const world::Terrain> bed;
    std::vector<planet::MagmaContact> contacts;
    auto& lava = workspace.magma.lava;
    const auto rebuild = [&] {
        if (!planet::collectMagmaContacts(*grid, columns.heightMeters, columns.basalDisplacementsMeters, faults,
                                          contacts, {lava, density}, &bed) ||
            !bed || contacts.size() != 1) {
            throw std::runtime_error("Missing supply bed");
        }
        return contacts.front().outletHeightMeters;
    };
    double before = rebuild();
    const auto cell = contacts.front().cellIndex;
    for (unsigned index = 0; index < 2; ++index) {
        const world::MagmaAmount amount{batch.mass, batch.internalEnergy};
        const planet::MagmaPath path{.cellIndex = cell,
                                     .markerIndex = 3,
                                     .direction = axis,
                                     .outletHeightMeters = before,
                                     .hostTemperatureKelvin = 300.,
                                     .feederWidthMeters = .2,
                                     .velocityMetersPerSecond = 4.,
                                     .transfer = {amount, amount}};
        const auto energy = columns.energyCounts[cell];
        if (!planet::advanceLava(materials, columns, budget, *bed, {&path, 1}, workspace, &flow) ||
            flow.lavaPulses.size() != index + 1 || lava.size() != 1) {
            throw std::runtime_error("Missing finite pulse");
        }
        const auto& pulse = flow.lavaPulses.back();
        const auto& deposit = lava.front();
        QuantityCount mass = deposit.floorMass + deposit.roofMass;
        for (const auto part : deposit.stationMass) {
            mass += part;
        }
        const auto emitted =
            budget.emitted.wholeJoules * planet::thermalCountsPerJoule + budget.emitted.fractionalCounts;
        requireSimulationCondition(
            failures,
            mass == (index + 1) * batch.mass && deposit.delivered.mass == mass && deposit.pulses == index + 1 &&
                pulse.emittedEnergy > 0 && pulse.conductedEnergy > 0 &&
                energy - columns.energyCounts[cell] == pulse.emittedEnergy && emitted == deposit.emittedEnergy &&
                deposit.delivered.internalEnergy == (index + 1) * batch.internalEnergy,
            "The same mass freezes once and the upper stock loses only the extra radiation");
        const auto after = rebuild();
        requireSimulationCondition(failures, after > before, "Successive pulses raise the same centre");
        if (currentTest.verbose) {
            std::printf(
                "Lava slope %g m pulse %u centre %.9f -> %.9f m, along strike %.8f / %.8f m³, exposure %.6g s\n",
                slopeHeight, index + 1, before, after, world::massKilograms({.mass = transported(pulse, 2)}) / density,
                world::massKilograms({.mass = transported(pulse, 6)}) / density, pulse.durationSeconds);
        }
        before = after;
    }
    const auto inventoryBefore = workspace.magma;
    const auto energyBefore = columns.energyCounts;
    const auto budgetBefore = budget;
    const planet::MagmaPath dry{};
    requireSimulationCondition(failures,
                               planet::advanceLava(materials, columns, budget, *bed, {&dry, 1}, workspace, &flow) &&
                                   workspace.magma == inventoryBefore && columns.energyCounts == energyBefore &&
                                   budget == budgetBefore,
                               "Disconnecting the source cannot move or radiate the solid deposit again");
    return {flow.lavaPulses[0], flow.lavaPulses[1]};
}

} // namespace

int runLavaPulseTests() {
    int failures{};
    const auto forward = erupt(failures, -10000.);
    const auto reverse = erupt(failures, 10000.);
    requireSimulationCondition(failures,
                               transported(forward[0], 2) > transported(forward[0], 6) &&
                                   transported(reverse[0], 2) < transported(reverse[0], 6),
                               "Reversing the bed reverses the preferred outlet under the same supply");
    requireSimulationCondition(failures,
                               forward[0].receivingHeightMeters[2] < forward[1].receivingHeightMeters[2] &&
                                   forward[0].speedMetersPerSecond[2] != forward[1].speedMetersPerSecond[2] &&
                                   transported(forward[0], 2) != transported(forward[1], 2),
                               "The frozen edge changes both head and discharge of the next pulse");
    return failures;
}

} // namespace derivean::simulation::test
