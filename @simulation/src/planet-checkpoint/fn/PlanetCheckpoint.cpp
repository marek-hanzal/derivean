#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"

#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::simulation::planet {
namespace {
using world::archive::require;
constexpr std::uint32_t physicsVersion = 10;

void validate(const PlanetState& state, std::uint64_t revision, std::uint64_t ticks) {
    require(hasReferenceGrid(state), "Inconsistent checkpoint grid");
    require(revision > ticks && revision < std::numeric_limits<std::uint64_t>::max() &&
                time::isFiniteSimulationClock(state.clock) && time::compareSimulationClocks(state.clock, {}) >= 0,
            "Inconsistent checkpoint time");
    if (const auto& solar = state.incidentSolarEnergy) {
        require(solar->durationSeconds > 0.0 && std::isfinite(solar->durationSeconds) &&
                    solar->joulesPerSquareMeter.size() == state.grid->totalCellCount &&
                    std::ranges::all_of(solar->joulesPerSquareMeter,
                                        [](double energy) {
                                            return std::isfinite(energy) && energy >= 0.0;
                                        }),
                "Invalid solar interval in checkpoint");
    }
}
} // namespace

std::shared_ptr<const world::MaterialInventory> saveCheckpoint(const std::filesystem::path& path,
                                                               const PlanetState& state, std::uint64_t revision,
                                                               std::uint64_t completedTicks, std::size_t capacity) {
    validate(state, revision, completedTicks);
    const auto reference = validatedInitialProfile(*state.materials->inventory);
    require(reference.has_value(), "Invalid initial material inventory in checkpoint");
    require(state.materials->hydrostaticProfile && reference->shells == state.materials->hydrostaticProfile->shells,
            "Inconsistent hydrostatic reference in checkpoint");
    world::archive::Encoder encoder;
    encoder(physicsVersion, state.configuration.seed, revision, completedTicks, state.clock.epochSeconds,
            state.clock.localSeconds, state.incidentSolarEnergy.has_value());
    if (const auto& solar = state.incidentSolarEnergy) {
        encoder(solar->durationSeconds, solar->joulesPerSquareMeter);
    }
    return world::saveInventory(path, *state.materials->inventory, encoder.bytes, capacity);
}

PlanetCheckpoint loadCheckpoint(const std::filesystem::path& path, std::size_t residentBlocks) {
    auto [inventory, bytes] = world::loadInventory(path, initialMaterialCatalog(), residentBlocks);
    world::archive::Decoder decoder{bytes};
    std::uint32_t version{};
    decoder(version);
    require(version == physicsVersion, "Unsupported planetary checkpoint version");
    PlanetCheckpoint checkpoint;
    auto& state = checkpoint.planet;
    state.grid = inventory.grid;
    auto profile = validatedInitialProfile(inventory);
    state.materials = buildPlanetMaterials(std::move(inventory), std::move(profile));
    require(state.materials != nullptr, "Invalid initial material inventory for hydrostatics");
    bool interval{};
    decoder(state.configuration.seed, checkpoint.revision, checkpoint.completedTicks, state.clock.epochSeconds,
            state.clock.localSeconds, interval);
    if (interval) {
        auto& solar = state.incidentSolarEnergy.emplace();
        decoder(solar.durationSeconds, solar.joulesPerSquareMeter);
    }
    decoder.finish();
    validate(state, checkpoint.revision, checkpoint.completedTicks);
    require(evaluatePlanet(state), "Cannot rebuild checkpoint sky");
    return checkpoint;
}
} // namespace derivean::simulation::planet
