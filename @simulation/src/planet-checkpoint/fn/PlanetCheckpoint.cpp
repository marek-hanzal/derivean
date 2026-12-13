#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"

#include "planet-checkpoint/fn/FaultFields.hpp"
#include "planet-checkpoint/fn/RecoverFlow.hpp"
#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "plate-survey/schema/PlateSurvey.hpp"
#include "terrain-publication/fn/PublishTerrain.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-archive/fn/MagmaFields.hpp"
#include "world-magma/fn/ValidateMagma.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::simulation::planet {
namespace {
using world::archive::require;
constexpr std::uint32_t physicsVersion = 20;

// Keep both directions on the same field order. The interval's signed changes
// and all fractional tails use the world's exact quantity representation.
void budgetFields(auto& stream, auto& value) {
    stream(value.absorbed.wholeJoules, value.absorbed.fractionalCounts, value.emitted.wholeJoules,
           value.emitted.fractionalCounts, value.radiogenic.wholeJoules, value.radiogenic.fractionalCounts);
}

void thermalFields(auto& stream, auto& history) {
    budgetFields(stream, history.budget);
    stream(history.anchor.epochSeconds, history.anchor.localSeconds);
    budgetFields(stream, history.anchorBudget);
    stream(history.appliedSurfaceMassCounts, history.appliedEnergyCounts);
}

bool sameSamples(const auto& first, const auto& second) {
    return first && second && *first == *second;
}

void validate(const PlanetState& state, std::uint64_t revision, std::uint64_t ticks) {
    require(hasReferenceGrid(state), "Inconsistent checkpoint grid");
    require(revision > ticks && revision < std::numeric_limits<std::uint64_t>::max() &&
                time::isFiniteSimulationClock(state.clock) && time::compareSimulationClocks(state.clock, {}) >= 0,
            "Inconsistent checkpoint time");
    const auto& inventory = *state.materials->inventory;
    require(!time::areSimulationClocksEqual(state.clock, {}) || inventory.underthrusts.empty(),
            "Unexpected initial underthrusts");
    require(!time::areSimulationClocksEqual(state.clock, {}) || inventory.magma == world::MagmaInventory{},
            "Unexpected initial magma");
    require(world::validMagma(inventory), "Invalid checkpoint magma");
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
    const auto reference = validatedPlanetProfile(*state.materials->inventory, state.clock, state.thermal);
    require(reference.has_value(), "Invalid checkpoint materials or thermal history");
    require(state.materials->hydrostaticProfile && reference->shells == state.materials->hydrostaticProfile->shells,
            "Inconsistent hydrostatic reference in checkpoint");
    world::archive::Encoder encoder;
    encoder(physicsVersion, state.configuration.seed, revision, completedTicks, state.clock.epochSeconds,
            state.clock.localSeconds, state.incidentSolarEnergy.has_value());
    if (const auto& solar = state.incidentSolarEnergy) {
        encoder(solar->durationSeconds, solar->joulesPerSquareMeter);
    }
    const auto& flow = state.materials->mantleFlow;
    require(static_cast<bool>(flow) == !time::areSimulationClocksEqual(state.clock, {}),
            "Missing or unexpected mantle interval");
    if (flow) {
        std::shared_ptr<const FaultSurvey> survey;
        const auto verified =
            recoverFlow(state, flow->start, flow->closedIntervalInputCounts, flow->closedIntervalSurfaceMassCounts,
                        flow->closedIntervalInputBudget, flow->openingFaults.get(), flow->openingUnderthrusts,
                        flow->openingMagma, survey);
        require(
            verified->durationSeconds == flow->durationSeconds && flow->faults &&
                sameFaultState(*verified->faults, *flow->faults) &&
                sameSamples(verified->plateSurvey, flow->plateSurvey) &&
                verified->outwardHeatCounts == flow->outwardHeatCounts && verified->transfers == flow->transfers &&
                verified->thrustTransfers == flow->thrustTransfers && verified->magmaPaths == flow->magmaPaths &&
                verified->lavaPulses == flow->lavaPulses && verified->sheetTransfers == flow->sheetTransfers &&
                verified->surfaceTransfers == flow->surfaceTransfers &&
                verified->basalTransfers == flow->basalTransfers &&
                verified->openingBasalDisplacementsMeters == flow->openingBasalDisplacementsMeters &&
                verified->openingHeightsMeters == flow->openingHeightsMeters &&
                verified->openingDynamicSupportMeters == flow->openingDynamicSupportMeters &&
                verified->openingUpperSupportMeters == flow->openingUpperSupportMeters &&
                sameSamples(verified->responses, flow->responses) && sameSamples(verified->motions, flow->motions) &&
                sameSamples(verified->upperResistancePascalsPerVolumeRate, flow->upperResistancePascalsPerVolumeRate) &&
                sameSamples(verified->loopRatesCubicMetersPerSecond, flow->loopRatesCubicMetersPerSecond) &&
                sameSamples(verified->conductanceWattsPerKelvin, flow->conductanceWattsPerKelvin),
            "Mismatched mantle interval");
        encoder(flow->start.epochSeconds, flow->start.localSeconds, flow->closedIntervalInputCounts,
                flow->closedIntervalSurfaceMassCounts);
        budgetFields(encoder, flow->closedIntervalInputBudget);
        faultFields(encoder, *flow->openingFaults);
        world::archive::underthrustFields(encoder, *state.grid, flow->openingUnderthrusts);
        world::archive::magmaFields(encoder, flow->openingMagma);
    }
    thermalFields(encoder, state.thermal);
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
    bool interval{};
    decoder(state.configuration.seed, checkpoint.revision, checkpoint.completedTicks, state.clock.epochSeconds,
            state.clock.localSeconds, interval);
    if (interval) {
        auto& solar = state.incidentSolarEnergy.emplace();
        decoder(solar.durationSeconds, solar.joulesPerSquareMeter);
    }
    time::SimulationClock start{};
    std::vector<world::QuantityCount> input;
    std::vector<world::QuantityCount> surfaceMass;
    ThermalBudget inputBudget{};
    FaultState openingFaults;
    std::vector<world::Underthrust> openingUnderthrusts;
    world::MagmaInventory openingMagma;
    if (!time::areSimulationClocksEqual(state.clock, {})) {
        decoder(start.epochSeconds, start.localSeconds, input, surfaceMass);
        budgetFields(decoder, inputBudget);
        require(state.grid && state.grid->totalCellCount == world::planetSurfaceCellCount, "Unexpected fault grid");
        openingFaults.markers.resize(world::planetSurfaceCellCount);
        faultFields(decoder, openingFaults);
        world::archive::underthrustFields(decoder, *state.grid, openingUnderthrusts);
        world::archive::magmaFields(decoder, openingMagma);
    }
    thermalFields(decoder, state.thermal);
    decoder.finish();
    auto profile = validatedPlanetProfile(inventory, state.clock, state.thermal);
    state.materials = buildPlanetMaterials(std::move(inventory), std::move(profile));
    require(state.materials != nullptr, "Invalid checkpoint materials or thermal history");
    validate(state, checkpoint.revision, checkpoint.completedTicks);
    std::shared_ptr<const FaultSurvey> survey;
    if (auto flow = recoverFlow(state, start, std::move(input), std::move(surfaceMass), inputBudget, &openingFaults,
                                openingUnderthrusts, openingMagma, survey)) {
        auto restored = std::make_shared<world::MaterialInventory>(*state.materials->inventory);
        require(flow->faults && state.materials->network &&
                    publishTerrain(*restored, *flow->faults, state.materials->network->densityKilogramsPerCubicMeter) &&
                    world::validUnderthrusts(*restored),
                "Cannot reconstruct checkpoint terrain or local underthrust intervals");
        auto materials = std::make_shared<PlanetMaterials>(*state.materials);
        materials->inventory = std::move(restored);
        materials->mantleFlow = std::move(flow);
        materials->faultSurvey = std::move(survey);
        state.materials = std::move(materials);
    }
    require(evaluatePlanet(state), "Cannot rebuild checkpoint sky");
    return checkpoint;
}
} // namespace derivean::simulation::planet
