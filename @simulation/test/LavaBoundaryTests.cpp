#include "SimulationTestSupport.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "magma-contact/fn/MagmaContacts.hpp"
#include "planet-checkpoint/fn/RecoverFlow.hpp"
#include "planet-probe/fn/DescribeLava.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava/fn/LavaChannel.hpp"
#include "world-terrain/schema/Terrain.hpp"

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

    marker.response.openingMeters = 0.;
    deposit.stationMass.front() = deposit.floorMass + deposit.roofMass;
    deposit.floorMass = deposit.roofMass = 0;
    deposit.gapVolumeCubicMeters = 0.;
    deposit.delivered = {deposit.stationMass.front(), deposit.stationMass.front()};
    magma.byCell.resize(grid->totalCellCount);
    magma.byCell.at(contacts.at(0).cellIndex) = {deposit.delivered, deposit.delivered};
    const auto admissible = [&] {
        return planet::exposedOpeningMagma(*grid, columns, magma, faults, density);
    };
    requireSimulationCondition(failures, world::validMagma(*grid, magma) && admissible(),
                               "Cold lava on a closed profile has a valid opening surface");
    --deposit.stationMass.front();
    ++deposit.floorMass;
    requireSimulationCondition(failures, world::validMagma(*grid, magma) && !admissible(),
                               "Even a one-count plug in a closed channel must fail before replay displaces it");
}

} // namespace

int runLavaBoundaryTests() {
    int failures{};
    checkLostSupport(failures);
    checkSeal(failures);
    return failures;
}

} // namespace derivean::simulation::test
