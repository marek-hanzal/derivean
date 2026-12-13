#include "SimulationTestSupport.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "planet/fn/PlanetState.hpp"
#include "terrain-publication/fn/PublishTerrain.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-archive/fn/MagmaFields.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>

namespace derivean::simulation::test {
namespace {

// Manufacture a prior transfer at a closed boundary. This checks continuation
// without running a geological history to produce the first damaged marker.
planet::PlanetState makeBoundary() {
    const auto initial = planet::initializePlanet({.seed = 42}).value();
    auto state = planet::advancePlanet(initial, planet::nextThermalAnchor({})).value();
    auto materials = std::make_shared<planet::PlanetMaterials>(*state.materials);
    auto inventory = std::make_shared<world::MaterialInventory>(*materials->inventory);
    materials->inventory = inventory;
    state.materials = materials;
    const auto& grid = *state.grid;
    const auto stock = [&](unsigned layer) -> world::MaterialBalance& {
        const auto address = world::columnAddress(grid, grid.transitionIntervals + layer, 0);
        auto& block = world::writableBlock(*inventory, address);
        return block.portions.at(block.ranges.front().first).balance;
    };
    constexpr world::QuantityCount mass = (world::UnsignedCount{1} << 80u) + 1;
    constexpr world::QuantityCount energy = (world::UnsignedCount{1} << 84u) + 1;
    auto& source = stock(2);
    auto& host = stock(3);
    source.mass -= 2 * mass;
    source.internalEnergy -= 2 * energy;
    host.mass += 2 * mass;
    host.internalEnergy += 2 * energy;
    planet::SilicateColumnState columns;
    if (!planet::readSilicateColumns(state, columns)) {
        throw std::runtime_error("Cannot recover the manufactured boundary");
    }
    inventory->surfaceDisplacementsMeters = columns.heightMeters;
    inventory->basalDisplacementsMeters = columns.basalDisplacementsMeters;
    if (!planet::publishTerrain(*inventory, *materials->mantleFlow->faults) || !inventory->terrain) {
        throw std::runtime_error("Cannot expose the manufactured outlet");
    }
    const auto column = world::terrainColumn(*inventory->terrain, grid.cellDirections.front());
    inventory->magma.byCell.resize(grid.totalCellCount);
    inventory->magma.byCell.front() = {{2 * mass, 2 * energy}, {mass, energy}};
    inventory->magma.outlets.push_back(
        {0, 0, grid.cellDirections.front(), column.surfaceHeightMeters, 1., {mass, energy}});
    return state;
}

nlohmann::json observeMagma(const planet::PlanetState& state) {
    return planet::describeVolume(*state.materials, state.grid->cellDirections.front(), 0.).at("magma");
}

bool rejects(std::string_view reason, auto operation) {
    try {
        operation();
    } catch (const std::runtime_error& error) {
        return std::string_view(error.what()).contains(reason);
    }
    return false;
}

void checkCorruption(int& failures, const std::filesystem::path& path, const planet::PlanetState& state) {
    auto candidate = state;
    auto materials = std::make_shared<planet::PlanetMaterials>(*state.materials);
    auto flow = std::make_shared<planet::MantleFlow>(*materials->mantleFlow);
    materials->mantleFlow = flow;
    candidate.materials = materials;
    const auto save = [&] {
        planet::saveCheckpoint(path, candidate, 4, 3, 1);
    };
    flow->magmaPaths.emplace_back();
    requireSimulationCondition(failures, rejects("Mismatched mantle interval", save),
                               "A stale magma path cannot replace a verified checkpoint");
    flow->magmaPaths.pop_back();
    const auto& inventory = *state.materials->inventory;
    auto continuation = world::loadInventory(path, inventory.definitions, 1).second;
    world::archive::Encoder original;
    world::archive::magmaFields(original, flow->openingMagma);
    const auto location = std::ranges::search(continuation, original.bytes);
    if (location.empty()) {
        throw std::runtime_error("Missing nonempty opening magma in the planetary continuation");
    }
    ++flow->openingMagma.byCell.at(0).extracted.internalEnergy;
    requireSimulationCondition(failures, rejects("Inconsistent mantle magma", save),
                               "Opening energy must replay to the exact cumulative accounts");
    const auto rejectsArchive = [&](std::string_view reason) {
        world::archive::Encoder altered;
        world::archive::magmaFields(altered, flow->openingMagma);
        if (altered.bytes.size() != location.size()) {
            throw std::runtime_error("Changing one field changed the archive layout");
        }
        std::ranges::copy(altered.bytes, location.begin());
        world::saveInventory(path, inventory, continuation, 1);
        return rejects(reason, [&] {
            static_cast<void>(planet::loadCheckpoint(path, 1));
        });
    };
    requireSimulationCondition(failures, rejectsArchive("Inconsistent mantle magma"),
                               "A fresh checksum cannot hide a one-count change to prior extraction energy");
    flow->openingMagma = state.materials->mantleFlow->openingMagma;
    flow->openingMagma.outlets.at(0).heightMeters -= 1.;
    requireSimulationCondition(failures, rejectsArchive("Invalid opening magma"),
                               "An opening outlet below the exposed surface cannot disappear in cooling");
    flow->openingMagma = state.materials->mantleFlow->openingMagma;
    flow->openingMagma.outlets.at(0).cellIndex = state.grid->totalCellCount;
    requireSimulationCondition(failures, rejectsArchive("Invalid opening magma"),
                               "A checksummed invalid opening outlet cannot enter the replay");
}

} // namespace

int runMagmaCheckpointTests() {
    int failures{};
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto directory = std::filesystem::current_path().filename() == "@simulation" ? "../.out" : ".out";
    const auto path = std::filesystem::path(directory) / ("magma-replay-" + std::to_string(stamp) + ".world");
    const auto start = makeBoundary();
    const auto partial = planet::advancePlanet(start, time::advanceSimulationClock(start.clock, 0.125)).value();
    const auto closing = planet::nextThermalAnchor(start.clock);
    const auto direct = planet::advancePlanet(start, closing).value();
    const auto boundary = observeMagma(start);
    const nlohmann::json opening{{"byCell", boundary.at("byCell")}, {"planet", boundary.at("planet")}};
    const auto closed = observeMagma(direct);
    // The split clock is still short of the boundary, but the duration rounds to the full interval.
    const auto beforeClosing = time::advanceSimulationClock(closing, -0x1p-36);
    const auto tentative = observeMagma(planet::advancePlanet(partial, beforeClosing).value());
    requireSimulationCondition(failures,
                               tentative.at("durationSeconds") == closed.at("durationSeconds") &&
                                   tentative.at("intervalClosed") == false && tentative.at("opening") == opening,
                               "A rounded duration cannot commit a tentative magma observation");
    for (const auto* expected : {&partial, &direct}) {
        const auto stored = planet::saveCheckpoint(path, *expected, 3, 2, 1);
        const auto restored = planet::loadCheckpoint(path, 1).planet;
        const auto& flow = *restored.materials->mantleFlow;
        const auto reading = observeMagma(restored);
        requireSimulationCondition(failures,
                                   reading.at("intervalClosed") == (expected == &direct) &&
                                       reading.at("opening") == opening && reading == observeMagma(*expected),
                                   "Cold partial and closed probes preserve the same opening accounts and held liquid");
        requireSimulationCondition(
            failures,
            flow.openingMagma == start.materials->inventory->magma &&
                flow.magmaPaths == expected->materials->mantleFlow->magmaPaths &&
                flow.transfers == expected->materials->mantleFlow->transfers &&
                stored->magma == expected->materials->inventory->magma &&
                restored.materials->inventory->magma == stored->magma,
            "The cold replay preserves the opening liquid and reconstructs the exact endpoint and transfers");
        if (expected == &partial) {
            const auto resumed = planet::advancePlanet(restored, closing).value();
            requireSimulationCondition(
                failures,
                observeMagma(resumed) == closed &&
                    resumed.materials->inventory->magma == direct.materials->inventory->magma &&
                    resumed.materials->mantleFlow->openingMagma == start.materials->inventory->magma &&
                    resumed.materials->mantleFlow->transfers == direct.materials->mantleFlow->transfers &&
                    resumed.thermal.budget == direct.thermal.budget,
                "A saved partial observation cannot spend or cool the opening liquid twice");
        }
    }
    checkCorruption(failures, path, direct);
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
