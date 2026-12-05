#include "game/type/GroundFlows.hpp"

#include "game/type/Game.hpp"
#include "game/type/WorldProjection.hpp"
#include "particles/type/VoxelContact.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "volcanism/fn/VolcanicDeposit.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"

#include <algorithm>

namespace derivean {
namespace {

constexpr auto TerrainPublicationInterval = std::chrono::milliseconds(250);
constexpr auto SolverBudget = std::chrono::milliseconds(5);
constexpr double BatchBudgetMs = 1.25;
constexpr int MaxBatch = 64;
constexpr int MaxQuantaPerFrame = 384;
constexpr double VisibleFlowRangeM = 50000.0;
constexpr size_t VisibleFlowCells = 2048;

std::optional<TerrainRegion> projectRegion(const geometry::TangentAnchor& anchor, volcanism::VolcanicFlowPatch patch) {
    const double angularRadius = patch.radiusM / anchor.radius;
    const double minimumCos = geometry::dot(anchor.up, patch.unitDir) - angularRadius;
    // Even the outer horizon lies well within this tangent-chart domain.
    if (minimumCos <= 0.5) return std::nullopt;
    const geometry::Vec3 local = geometry::ecefToLocal(anchor, patch.unitDir * anchor.radius);
    const double reach = patch.radiusM / (minimumCos * minimumCos);
    return TerrainRegion{local.x - reach, local.x + reach, local.z - reach, local.z + reach};
}

void queuePatches(GroundFlows& state, std::span<const volcanism::VolcanicFlowPatch> patches) {
    for (const auto& patch : patches) {
        const auto same = std::find_if(state.pending.begin(), state.pending.end(), [&](const auto& other) {
            return patch.unitDir.x == other.unitDir.x && patch.unitDir.y == other.unitDir.y &&
                   patch.unitDir.z == other.unitDir.z;
        });
        if (same == state.pending.end()) state.pending.push_back(patch);
        else same->radiusM = std::max(same->radiusM, patch.radiusM);
    }
}

void resolvePlacements(Game& game, double throughCalendar) {
    auto& pending = game.thermalPlacements;
    while (!pending.empty() && pending.front().calendar <= throughCalendar) {
        const ThermalPlacement placement = pending.front();
        pending.pop_front();
        const auto item = game.worldEdits.find(placement.key);
        if (item == game.worldEdits.end() || item->second.seq != placement.seq) continue;
        WorldVoxelEdit& edit = item->second;
        edit.priorContact = placementContact(game, edit.ecef);
        if (!withinLocalProjection(game.anchor, edit.ecef)) continue;
        const auto local = geometry::ecefToLocal(game.anchor, edit.ecef);
        const Cell point = cellAt({local.x, local.y, local.z});
        const auto projected = game.localEditKeys.find(point);
        if (projected == game.localEditKeys.end() || projected->second.empty() ||
            projected->second.back() != placement.key) continue;
        setTerrainEdit(game.edits, point, edit.material, edit.priorContact);
        noteEdited(game.stream, chunkOf(point));
    }
}

void integrate(Game& game) {
    using Clock = std::chrono::steady_clock;
    GroundFlows& state = game.groundFlows;
    const auto deadline = Clock::now() + SolverBudget;
    state.solverReady = false;
    // Never integrate live volcanism past a pending or imminent geological commit boundary, so
    // post-commit eruptions cannot leak into the pre-commit planet before geology commits.
    const double maxTarget = std::min({
        game.calendar.seconds,
        planet::stagedGeologyCommitSeconds(game.nature.sphere),
        planet::safeAsyncWeatherHorizonSeconds(game.nature.sphere, game.calendar.seconds),
    });
    for (int remaining = MaxQuantaPerFrame; remaining > 0;) {
        // A placement made while the flow solver is catching up needs exactly the heat
        // accumulated on that date, before advancing over subsequent contact.
        const double target = game.thermalPlacements.empty() ? maxTarget :
            std::min(maxTarget, game.thermalPlacements.front().calendar);
        const int batch = std::min(state.solverBatch, remaining);
        const auto start = Clock::now();
        auto update = planet::advanceWorldVolcanicFlows(game.nature.sphere, target, batch, /*deferSnapshotRefresh=*/true);
        queuePatches(state, update.changedPatches);
        const auto end = Clock::now();
        remaining -= batch;
        if (update.ready) {
            resolvePlacements(game, target);
            if (target == maxTarget) {
                state.solverReady = (maxTarget == game.calendar.seconds);
                break;
            }
        } else {
            // Keep each batch short even as the number of active flow cells grows.
            const double ms = std::chrono::duration<double, std::milli>(end - start).count();
            const double suggested = batch * BatchBudgetMs / std::max(ms, 0.01);
            state.solverBatch = int(std::clamp(suggested, 1.0, double(MaxBatch)));
        }
        if (Clock::now() >= deadline) break;
    }
    // Refresh cachedMaterialMemory at most once per frame after all volcanic sub-batches complete.
    planet::flushWorldVolcanicMaterialSnapshot(game.nature.sphere);
}

} // namespace

float placementContact(const Game& game, geometry::Vec3 ecef) {
    const auto& world = game.nature.sphere;
    // The solver may already have heat that has not reached the geometry publication threshold.
    const auto* snapshot = planet::activeVolcanicDeposits(world);
    return snapshot ? float(volcanism::sampleVolcanicDeposit(*snapshot, geometry::normalized(ecef), 0.0).contactSeconds) : 0.0f;
}

void advanceGroundFlows(Game& game) {
    GroundFlows& state = game.groundFlows;
    integrate(game);
    if (state.pending.empty()) return;
    const auto now = std::chrono::steady_clock::now();
    if (now < state.nextPublication) return;
    state.nextPublication = now + TerrainPublicationInterval;

    std::vector<TerrainRegion> regions;
    regions.reserve(state.pending.size());
    for (const auto& patch : state.pending) {
        if (const auto region = projectRegion(game.anchor, patch)) regions.push_back(*region);
    }
    state.pending.clear();
    game.nature.publishPlanetSnapshot();
    invalidateTerrain(game.stream, regions);
    invalidateCubes(game.cubes, regions);
    const auto& water = game.waterFlow;
    const double span = water.size * water.cell;
    if (span > 0.0) {
        state.waterTerrainDirty |= std::any_of(regions.begin(), regions.end(), [&](TerrainRegion region) {
            return water.originX <= region.maxX && water.originX + span >= region.minX &&
                   water.originZ <= region.maxZ && water.originZ + span >= region.minZ;
        });
    }
}

void projectGroundFlows(const Game& game, Frame& frame) {
    const GroundFlows& state = game.groundFlows;
    const bool currentTerrain = (!game.nature.planetSnapshot || !planet::planetVolcanicDeposits(*game.nature.planetSnapshot)) ||
                               (game.cubes.pendingRefresh == 0 && refreshedTerrain(game.stream));
    frame.volcanicFlowsReady = state.solverReady && state.pending.empty() && currentTerrain;
    const auto& anchor = game.anchor;
    const geometry::Vec3 observer = geometry::normalized(anchor.up * anchor.radius
                              + anchor.east * frame.eye[0] + anchor.south * frame.eye[2]);
    const auto samples = volcanism::volcanicFlowsNear(game.nature.sphere.volcanicFlows, observer, VisibleFlowRangeM, VisibleFlowCells);
    frame.volcanicFlows.reserve(samples.size());
    for (const volcanism::VolcanicFlowSample& sample : samples) {
        const auto floor = geometry::ecefToLocal(anchor, sample.unitDir * (anchor.radius + sample.floorAltitudeM));
        const auto velocity = geometry::ecefVectorToLocal(anchor, sample.velocity);
        frame.volcanicFlows.push_back({{floor.x, sample.floorAltitudeM, floor.z}, float(sample.depthM),
            float(sample.radiusM), float(sample.temperatureK), float(velocity.x), float(velocity.z),
            float(sample.opticalDepth), sample.kind == volcanism::VolcanicFlowKind::Lava
                ? VolcanicFlowKind::Lava : VolcanicFlowKind::Pyroclastic,
            float(sample.coreTemperatureK), float(sample.baseTemperatureK)});
    }
}

} // namespace derivean
