#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "seismic-mechanics/schema/SubsurfaceMeltDonorReservoir.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::engine::seismicMechanics {

struct OpenedSeismicFissureRecord {
    PersistentSeismicFissureEdit fissure{};
    AuthoritativeMeltAvailabilitySample meltAvailability{};
    ConservedFissureMeltTransaction meltTransaction{};
};

struct LiveSeismicStepOutcome {
    bool seismicLedgerChanged = false;
    bool thermalCoolingBucketChanged = false;
    std::vector<SeismicWaveEvent> newlyActivatedWaves;
    std::vector<OpenedSeismicFissureRecord> newlyOpenedFissures;
};

void synchronizeLiveSeismicSystem(LiveSeismicSystem& system, std::uint64_t runIdentity, std::uint64_t matterRevision,
                                  std::uint64_t planetSeed, double planetRadiusMeters,
                                  double surfaceGravityMetersPerSecondSquared,
                                  const surfaceBolides::ExactBolideTimestamp& currentTimestamp);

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

void appendRockfallDynamicVoxelInstances(const LiveSeismicSystem& system,
                                         std::vector<surfaceBolides::DynamicSurfaceVoxelInstance>& instancesOut);

void collectActiveVolumetricPlumeInstances(const LiveSeismicSystem& system,
                                           std::vector<VolumetricPlumeInstance>& plumesOut);

} // namespace derivean::engine::seismicMechanics
