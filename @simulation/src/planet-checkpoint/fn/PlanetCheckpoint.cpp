#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "planet-checkpoint/fn/FlowFields.hpp"
#include "planet-checkpoint/fn/PlanetFields.hpp"
#include "planet/fn/ChemicalBalance.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "silicate-motion/fn/FlowGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/constant/Resolution.hpp"

namespace derivean::simulation::planet {
namespace {
using world::archive::require;
constexpr std::uint32_t physicsVersion = 6;

std::vector<std::string> names(const auto& basis) {
    return {basis.begin(), basis.end()};
}

void validate(const PlanetState& state, std::uint64_t revision, std::uint64_t ticks) {
    require(state.grid && state.materials && state.materials->inventory &&
                state.materials->inventory->grid == state.grid && state.grid->panelWidth == world::planetPanelWidth &&
                state.grid->totalCellCount == world::planetSurfaceCellCount,
            "Inconsistent checkpoint grid");
    require(revision > ticks && revision < std::numeric_limits<std::uint64_t>::max() &&
                time::isFiniteSimulationClock(state.clock) && time::compareSimulationClocks(state.clock, {}) >= 0,
            "Inconsistent checkpoint time");
    const auto& last = state.materials->inventory->lastTransferInstant;
    require(!last || *last <= world::exactSum(state.clock.epochSeconds, state.clock.localSeconds),
            "Checkpoint contains uncommitted material");
    if (const auto& origin = state.materials->flowOrigin) {
        require(origin->inventory && origin->inventory->grid == state.grid &&
                    world::validSurfaceDisplacements(*origin->inventory) &&
                    time::isFiniteSimulationClock(origin->clock) &&
                    time::compareSimulationClocks(origin->clock, {}) >= 0 &&
                    time::compareSimulationClocks(origin->clock, state.clock) < 0 &&
                    (!last || *last <= world::exactSum(origin->clock.epochSeconds, origin->clock.localSeconds)),
                "Inconsistent flow origin");
        PlanetMaterials initial = *state.materials;
        initial.inventory = origin->inventory;
        initial.flowOrigin.reset();
        initial.magmaOcean.mechanicalChangeJoules = origin->mechanicalChangeJoules;
        initial.magmaOcean.evolved = origin->evolved;
        initial.magmaOcean.gasBoundaryWorkJoules = origin->gasBoundaryWorkJoules;
        require(magma::refreshMagmaOcean(initial.magmaOcean, *initial.inventory) &&
                    chemicalBalanceAfterRefresh(initial) &&
                    time::compareSimulationClocks(
                        state.clock, time::advanceSimulationClock(origin->clock, motion::stableSeconds(initial))) < 0,
                "Invalid physical interval");
    }
    const auto& solar = state.incidentSolarEnergy;
    require(!solar || (solar->durationSeconds > 0 && solar->joulesPerSquareMeter.size() == state.grid->totalCellCount),
            "Incomplete solar interval");
}
} // namespace

std::shared_ptr<const world::MaterialInventory> saveCheckpoint(const std::filesystem::path& path,
                                                               const PlanetState& state, std::uint64_t revision,
                                                               std::uint64_t completedTicks, std::size_t capacity) {
    validate(state, revision, completedTicks);
    require(chemicalBalance(*state.materials).has_value(), "Inconsistent planetary chemistry");
    world::archive::Encoder encoder;
    encoder(physicsVersion, names(chemistry::elementNames), names(atmosphere::gasNames), state.configuration.seed,
            revision, completedTicks, state.clock.epochSeconds, state.clock.localSeconds,
            state.incidentSolarEnergy.has_value());
    if (const auto& solar = state.incidentSolarEnergy) {
        encoder(solar->durationSeconds, solar->joulesPerSquareMeter);
    }
    storage::history(encoder, *state.materials);
    storage::reservoirs(encoder, *state.materials, *state.grid);
    storage::flowFields(encoder, *state.materials);
    return world::saveInventory(path, *state.materials->inventory, encoder.bytes, capacity);
}

PlanetCheckpoint loadCheckpoint(const std::filesystem::path& path, std::size_t residentBlocks) {
    auto [inventory, bytes] = world::loadInventory(path, magma::materialCatalog(), residentBlocks);
    world::archive::Decoder decoder{bytes};
    std::uint32_t version{};
    std::vector<std::string> savedElements, savedGases;
    decoder(version, savedElements, savedGases);
    require(version == physicsVersion && savedElements == names(chemistry::elementNames) &&
                savedGases == names(atmosphere::gasNames),
            "Unsupported planetary physics or chemical basis");
    PlanetCheckpoint checkpoint;
    auto& state = checkpoint.planet;
    state.grid = inventory.grid;
    require(state.grid && state.grid->panelWidth == world::planetPanelWidth, "Unsupported checkpoint grid");
    bool interval{};
    decoder(state.configuration.seed, checkpoint.revision, checkpoint.completedTicks, state.clock.epochSeconds,
            state.clock.localSeconds, interval);
    if (interval) {
        auto& solar = state.incidentSolarEnergy.emplace();
        decoder(solar.durationSeconds, solar.joulesPerSquareMeter);
    }
    auto materials = std::make_shared<PlanetMaterials>();
    materials->inventory = std::make_shared<const world::MaterialInventory>(std::move(inventory));
    storage::history(decoder, *materials);
    storage::reservoirs(decoder, *materials, *state.grid);
    storage::flowFields(decoder, *materials);
    decoder.finish();
    state.materials = materials;
    validate(state, checkpoint.revision, checkpoint.completedTicks);
    require(magma::refreshMagmaOcean(materials->magmaOcean, *materials->inventory), "Cannot rebuild silicate readings");
    require(chemicalBalanceAfterRefresh(*materials).has_value(), "Inconsistent planetary chemistry");
    auto restored = evaluatePlanet(state.configuration, state.grid, state.materials, state.clock, nullptr);
    require(restored.has_value(), "Cannot rebuild checkpoint sky");
    restored->incidentSolarEnergy = std::move(state.incidentSolarEnergy);
    state = std::move(*restored);
    return checkpoint;
}
} // namespace derivean::simulation::planet
