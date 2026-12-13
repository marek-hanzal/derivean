#include "SimulationTestSupport.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "magma-contact/fn/MagmaContacts.hpp"
#include "magma-transport/fn/SettleMagma.hpp"
#include "planet-checkpoint/fn/RecoverFlow.hpp"
#include "planet-probe/fn/DescribeLava.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava/fn/LavaChannel.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/schema/Terrain.hpp"

#include <cmath>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

void checkLostSupport(int& failures) {
    auto inventory = std::make_shared<world::MaterialInventory>();
    inventory->grid = world::buildWorldGrid(1, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto flow = std::make_shared<planet::MantleFlow>();
    planet::PlanetMaterials materials{.inventory = inventory};
    materials.mantleFlow = flow;
    flow->durationSeconds = 120.;
    auto opening = std::make_shared<planet::FaultState>();
    opening->markers.resize(inventory->grid->totalCellCount);
    opening->markers[4] = {.direction = {0., 0., -1.}, .normal = {1., 0., 0.}, .response = {.fractured = true}};
    flow->openingFaults = opening;
    auto settled = std::make_shared<planet::FaultState>(*opening);
    settled->markers[4] = {};
    flow->faults = settled;
    world::LavaDeposit deposit{4, 1, {10, 20}, 2, 4};
    deposit.stationMass.front() = 10;
    flow->openingMagma.lava = {deposit};
    inventory->magma.assimilated = deposit.delivered;
    for (const auto cell : {0U, 5U}) {
        auto after = nlohmann::json::object();
        const auto count = cell == 5 ? 1U : 0U;
        requireSimulationCondition(failures,
                                   planet::appendLava(after, materials, cell) &&
                                       after.at("lava").at("opening").at("deposits").size() == count &&
                                       after.at("lava").at("planet").at("pulseCount") == 0,
                                   cell == 5 ? "A melted frame retains its original host for the opening receipt"
                                             : "A distant marker losing support cannot invalidate an unrelated probe");
    }
    flow->openingFaults.reset();
    auto invalid = nlohmann::json::object();
    requireSimulationCondition(failures, !planet::appendLava(invalid, materials, 0),
                               "No host after losing both frames");
}

void checkSeal(int& failures) {
    const auto grid = world::buildWorldGrid(3, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    planet::FaultState faults;
    faults.markers.resize(grid->totalCellCount);
    auto& marker = faults.markers[3];
    marker = {.direction = {0., 0., 1.},
              .normal = {1., 0., 0.},
              .response = {.openingMeters = 16., .verticalSlipMeters = 4., .fractured = true},
              .lengthMeters = 64.,
              .depthMeters = 8.,
              .accumulatedSlipMeters = 4.,
              .tensileFailure = true};
    planet::SilicateColumnState columns;
    columns.heightMeters.assign(grid->totalCellCount, 1000.);
    columns.basalDisplacementsMeters.resize(grid->totalCellCount);
    std::vector<planet::MagmaContact> contacts;
    std::shared_ptr<const world::Terrain> bed;
    constexpr double density = 4000.;
    world::MagmaInventory magma;
    const auto collect = [&] {
        return planet::collectMagmaContacts(*grid, columns.heightMeters, columns.basalDisplacementsMeters, faults,
                                            contacts, {magma.lava, density}, &bed) &&
               bed && contacts.size() == 1;
    };
    if (!collect() || contacts.front().mouthWidthMeters != .5) {
        throw std::runtime_error("Missing clean lava mouth");
    }
    const auto& channel = bed->rifts.at(0);
    const auto area = world::lavaChannelAreaSquareMeters(channel);
    auto& deposit = magma.lava.emplace_back();
    deposit.markerIndex = 3;
    deposit.pulses = 1;
    if (!world::quantizeMass(density * world::lavaChannelVolumeCubicMeters(channel, 4.25), deposit.floorMass) ||
        !world::quantizeMass(density * area * .125, deposit.roofMass)) {
        throw std::runtime_error("Cannot fill channel");
    }
    // A positive gap narrower than the spacing at this terrain altitude.
    deposit.gapVolumeCubicMeters = area * 0x1p-47;
    requireSimulationCondition(failures,
                               collect() && bed->rifts.at(0).lava.roofMeters > 0. &&
                                   !world::hasTerrainGap(world::terrainColumn(*bed, marker.direction)) &&
                                   contacts.front().mouthWidthMeters == 0.,
                               "A solid roof seals a vent even when absolute gap endpoints round to the same height");

    // A neighbouring delivery thickens an 8 m layer by 5 cm. Increasing
    // the overlap of a depth-limited fault exposes the previous roof seats.
    marker.depthMeters = 10.;
    const double radius = grid->planetRadiusMeters;
    const auto setThickness = [&](double thickness) {
        const double base = radius - grid->sphericalRadiiMeters[grid->sphericalRadiiMeters.size() - 3] +
                            world::radialHeightMeters(radius, -thickness);
        columns.heightMeters.assign(grid->totalCellCount, 0.);
        columns.basalDisplacementsMeters.assign(grid->totalCellCount, base);
    };
    setThickness(8.);
    const auto mass = deposit.floorMass + deposit.roofMass;
    deposit.delivered = {mass, mass};
    magma.byCell.resize(grid->totalCellCount);
    magma.byCell.at(contacts.at(0).cellIndex) = {deposit.delivered, deposit.delivered};
    deposit.gapVolumeCubicMeters = area * .032;
    if (!collect() || contacts.front().mouthWidthMeters != 0.) {
        throw std::runtime_error("Missing sealed profile at limited depth");
    }
    planet::MantleNetwork network{};
    network.densityKilogramsPerCubicMeter = density;
    network.gravityMetersPerSecondSquared = 10.;
    auto unsupported = magma;
    auto& roof = unsupported.lava.front();
    roof.floorMass += roof.roofMass;
    if (!world::quantizeMass(density * area * .001, roof.roofMass)) {
        throw std::runtime_error("Cannot quantize the 1 mm roof");
    }
    roof.floorMass -= roof.roofMass;
    requireSimulationCondition(failures,
                               world::validMagma(*grid, unsupported) &&
                                   !planet::exposedOpeningMagma(*grid, columns, unsupported, faults, network),
                               "A balanced 1 mm roof over 0.5 m needs 7.5 MPa even before replay");
    planet::MantleWorkspace workspace{};
    workspace.magma = magma;
    workspace.faults.strength.resize(grid->totalCellCount);
    for (auto& strength : workspace.faults.strength) {
        strength.tensileStrengthPascals = 1.e6;
    }
    const auto& settled = workspace.magma.lava.front();
    const auto refit = [&] {
        return planet::settleMagma(*grid, columns, faults, network, workspace, contacts);
    };
    setThickness(8.001);
    requireSimulationCondition(failures, refit() && settled == deposit,
                               "A supported roof survives a small thickness increase");
    setThickness(8.05);
    requireSimulationCondition(failures,
                               refit() && !settled.roofMass && settled.gapVolumeCubicMeters == 0. &&
                                   settled.floorMass == deposit.floorMass + deposit.roofMass &&
                                   world::validMagma(*grid, workspace.magma) &&
                                   planet::exposedOpeningMagma(*grid, columns, workspace.magma, faults, network),
                               "The deeper cut loses support and conserves the returned plug before publication");
    marker.response.openingMeters = 0.;
    deposit.stationMass.front() = deposit.floorMass + deposit.roofMass;
    deposit.floorMass = deposit.roofMass = 0;
    deposit.gapVolumeCubicMeters = 0.;
    const auto admissible = [&] {
        return planet::exposedOpeningMagma(*grid, columns, magma, faults, network);
    };
    requireSimulationCondition(failures, world::validMagma(*grid, magma) && admissible(),
                               "Cold lava on a closed profile has a valid opening surface");
    --deposit.stationMass.front();
    ++deposit.floorMass;
    requireSimulationCondition(failures, world::validMagma(*grid, magma) && !admissible(),
                               "Even a one-count plug in a closed channel must fail before replay displaces it");
}

void checkHistory(int& failures) {
    planet::FaultState faults;
    auto& marker = faults.markers.emplace_back();
    auto clock = planet::nextThermalAnchor({});
    world::MagmaInventory magma;
    auto& deposit = magma.lava.emplace_back();
    const auto phase = planet::silicateMeltingInterval(0.);
    constexpr double density = 4000.;
    world::QuantityCount retained{};
    if (!phase || !world::quantizeMass(density, deposit.delivered.mass) ||
        !world::quantizeHeat(density * (planet::silicateHeatCapacityJoulesPerKilogramKelvin * phase->solidusKelvin),
                             retained)) {
        throw std::runtime_error("Missing one cubic metre of cold silicate");
    }
    deposit.pulses = 1;
    deposit.delivered.internalEnergy = retained + 2;
    deposit.conductedEnergy = deposit.emittedEnergy = 1;
    deposit.floorMass = deposit.roofMass = deposit.delivered.mass / 4;
    deposit.stationMass.front() = deposit.delivered.mass / 2;
    deposit.gapVolumeCubicMeters = .5;
    const auto accepted = [&] {
        return planet::validLavaHistory(magma, faults, clock, density);
    };
    requireSimulationCondition(failures, accepted(), "One event can drain half of a cubic metre");
    ++deposit.conductedEnergy;
    requireSimulationCondition(failures, !accepted(), "One extra heat count conducted out of a single pulse");
    --deposit.conductedEnergy;
    deposit.gapVolumeCubicMeters = std::nextafter(.5, 1.);
    requireSimulationCondition(failures, !accepted(), "A gap cannot exceed all material outside the channel");
    deposit.gapVolumeCubicMeters = .5;
    marker.firstFailure = clock;
    requireSimulationCondition(failures, !accepted(), "A failure exactly at the boundary has not supplied liquid");
    clock = planet::nextThermalAnchor(clock);
    deposit.pulses = 2;
    requireSimulationCondition(failures, !accepted(), "Two pulses need two intervals after failure");
    marker.firstFailure = {};
    requireSimulationCondition(failures, accepted(), "Two pulses in two intervals");
    deposit.conductedEnergy = retained;
    requireSimulationCondition(failures, !accepted(), "Multiple pulses cannot give away their retained heat");
    deposit.conductedEnergy = 1;
    clock = chronology::planetGenerationEnd;
    deposit.pulses = 2097;
    requireSimulationCondition(failures, accepted(), "Count every completed generation interval");
    ++deposit.pulses;
    requireSimulationCondition(failures, !accepted(), "Generation alone cannot include a live interval");
    clock = planet::nextThermalAnchor(clock);
    requireSimulationCondition(failures, accepted(), "First complete live interval after generation");
}

} // namespace

int runLavaBoundaryTests() {
    int failures{};
    checkLostSupport(failures);
    checkSeal(failures);
    checkHistory(failures);
    return failures;
}

} // namespace derivean::simulation::test
