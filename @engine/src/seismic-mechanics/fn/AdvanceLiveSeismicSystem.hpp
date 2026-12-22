#pragma once

#include "history/schema/CausalEventBatch.hpp"
#include "planet-run/fn/CommitLiveHistoryBatch.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "seismic-mechanics/schema/SubsurfaceMeltDonorReservoir.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::seismicMechanics {

struct OpenedSeismicFissureRecord {
    PersistentSeismicFissureEdit fissure{};
    AuthoritativeMeltAvailabilitySample meltAvailability{};
    ConservedFissureMeltTransaction meltTransaction{};
};

enum class LiveSeismicHistoryBindingTargetKind : std::uint8_t {
    ActiveWave = 0U,
    FissureEdit = 1U,
    RockfallCarve = 2U,
    DepositedTalusPatch = 3U,
    NewlyActivatedWave = 4U,
    NewlyOpenedFissure = 5U,
};

struct LiveSeismicHistoryBinding {
    LiveSeismicHistoryBindingTargetKind targetKind = LiveSeismicHistoryBindingTargetKind::ActiveWave;
    std::size_t batchEntryIndex = 0U;
    std::size_t causeBatchEntryIndex = simulation::history::noLocalCauseEventIndex;
    std::size_t targetIndex = 0U;
    std::uint64_t waveEventIdentifier = 0U;
};

// Mass-, volume-, and enthalpy-conserving packet emitted whenever a carved rockfall boulder lands on, is evicted onto,
// or is settled onto mobile liquid. Carries both the surface-flow absorption payload and the full fallback boulder
// voxel so any unabsorbed boulder falls back strictly into LiveSeismicLedger::depositedTalusPatches.
struct LandedLiquidRockfallBoulderPacket {
    surfaceBolides::LandedLiquidEjectaPacket liquidAbsorptionPacket{};
    surfaceBolides::ActiveBallisticEjectaVoxel fallbackBoulder{};
};

struct LiveSeismicStepOutcome {
    bool seismicLedgerChanged = false;
    bool thermalCoolingBucketChanged = false;
    bool mandatoryWriteFailed = false;
    std::string historyCommitError{};
    std::size_t skippedOptionalHistoryEventCount = 0U;
    std::vector<SeismicWaveEvent> newlyActivatedWaves;
    std::vector<OpenedSeismicFissureRecord> newlyOpenedFissures;
    std::vector<LandedLiquidRockfallBoulderPacket> landedIntoLiquidRockfallBoulders;
    simulation::history::CausalEventBatch pendingHistoryEvents{};
    std::vector<LiveSeismicHistoryBinding> pendingHistoryBindings{};
};

[[nodiscard]] LandedLiquidRockfallBoulderPacket buildLandedLiquidRockfallBoulderPacket(
    const surfaceBolides::ActiveBallisticEjectaVoxel& boulder) noexcept;

void synchronizeLiveSeismicSystem(LiveSeismicSystem& system, std::uint64_t runIdentity, std::uint64_t matterRevision,
                                  std::uint64_t planetSeed, double planetRadiusMeters,
                                  double surfaceGravityMetersPerSecondSquared,
                                  const surfaceBolides::ExactBolideTimestamp& currentTimestamp,
                                  LiveSeismicStepOutcome* settledOutcomeOut = nullptr);

void registerSeismicWaveEvent(LiveSeismicSystem& system, const SeismicWaveEvent& waveEvent);

void registerVolumetricPlumeTrack(LiveSeismicSystem& system, std::uint64_t eventIdentifier,
                                  const surfaceBolides::ExactBolideTimestamp& spawnTimestamp,
                                  const VolumetricPlumeInstance& instance);

// Explicitly triggers a physical near-field fault rupture (or strong seismic wave) at centerDirectionUnit,
// opening a permanent 0.25 m brittle fissure (with strictly material-first emergent melt gating) and evaluating
// Newmark (1965) rockfall detachment on nearby steep rock scarps.
[[nodiscard]] LiveSeismicStepOutcome injectPhysicalNearFieldSeismicEvent(
    LiveSeismicSystem& system, const SeismicWaveEvent& waveEvent, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief& relief, const glm::dvec3& observerDirectionUnit,
    double atmosphericPressureScale, bool allowGroundFissure = true, bool allowNewmarkRockfall = true,
    simulation::history::CausalHistoryLedger* historyLedger = nullptr);

// Deterministically synthesizes permanent coseismic fissures, carved rockfall scarps, and settled talus from the
// world-fixed fault-recurrence schedule over the full [historyStartTimestamp, targetTimestamp) interval in
// deterministic batches (deduplicated by event ID), while limiting active transient waves to a short rolling horizon.
[[nodiscard]] LiveSeismicStepOutcome catchUpLiveSeismicHistoryAtRegion(
    LiveSeismicSystem& system, const surfaceBolides::ExactBolideTimestamp& historyStartTimestamp,
    const surfaceBolides::ExactBolideTimestamp& targetTimestamp, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief& relief, const glm::dvec3& regionDirectionUnit,
    double atmosphericPressureScale, simulation::history::CausalHistoryLedger* historyLedger = nullptr);

// Advances tectonic seismic scheduling, P/S/Rayleigh wave superposition, closed-form rockfall boulder flight,
// permanent talus deposition, fissure melt cooling, and 3D volumetric plume aging.
[[nodiscard]] LiveSeismicStepOutcome advanceLiveSeismicSystem(
    LiveSeismicSystem& system, const surfaceBolides::ExactBolideTimestamp& targetTimestamp,
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief& relief,
    const surfaceExplorer::SurfaceExplorer& explorer, double atmosphericPressureScale,
    simulation::history::CausalHistoryLedger* historyLedger = nullptr);

// Finalizes ownership handoff for landed rockfall boulders targeting mobile liquid: packets absorbed by an active wet
// LocalSurfaceFlowPatch are already conserved in fluid state, while every unabsorbed boulder falls back strictly into
// LiveSeismicLedger::depositedTalusPatches so zero carved cliff volume or mass is ever lost.
void resolveLandedLiquidRockfallHandoff(LiveSeismicSystem& system,
                                        std::span<const LandedLiquidRockfallBoulderPacket> landedBoulders,
                                        std::span<const std::uint8_t> absorbedByFlowPatch,
                                        bool& seismicLedgerChangedOut,
                                        simulation::history::CausalHistoryLedger* historyLedger = nullptr,
                                        LiveSeismicStepOutcome* historyOutcomeOut = nullptr);

void bindCommittedLiveSeismicHistoryIdentifiers(LiveSeismicSystem& system, LiveSeismicStepOutcome& outcome,
                                                const simulation::history::CommittedEventBatchResult& committedBatch);

template <class Controller>
[[nodiscard]] std::expected<simulation::history::CommittedEventBatchResult, std::string> commitLiveSeismicHistoryBatch(
    Controller& runController, LiveSeismicSystem& system, LiveSeismicStepOutcome& outcome) {
    return planetRun::commitPreparedLiveHistoryBatch(
        runController, system.sourceRunIdentity, outcome,
        [&](const simulation::history::CommittedEventBatchResult& committed) {
            bindCommittedLiveSeismicHistoryIdentifiers(system, outcome, committed);
        });
}

void appendRockfallDynamicVoxelInstances(const LiveSeismicSystem& system,
                                         std::vector<surfaceBolides::DynamicSurfaceVoxelInstance>& instancesOut);

void collectActiveVolumetricPlumeInstances(const LiveSeismicSystem& system,
                                           std::vector<VolumetricPlumeInstance>& plumesOut);

} // namespace derivean::engine::seismicMechanics
