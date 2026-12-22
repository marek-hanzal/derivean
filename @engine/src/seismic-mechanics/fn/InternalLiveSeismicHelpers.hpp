#pragma once

#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace derivean::engine::seismicMechanics::detail {

struct SeismicHistoryBatchContext {
    std::unordered_map<std::uint64_t, std::size_t> waveBatchIndexByEventIdentifier;
    std::uint32_t eventSequence = 0U;
    bool failed = false;
    std::string errorMessage{};
};

struct SeismicStepRollbackSnapshot {
    liveSurfaceTime::ExactLiveSurfaceTimestamp currentTimestamp{};
    std::vector<SeismicWaveEvent> activeWaves;
    std::vector<ballisticVoxels::ActiveBallisticVoxel> rockfallBoulders;
    std::vector<ActiveVolumetricPlumeTrack> activePlumes;
    std::unordered_map<std::uint32_t, SubsurfaceMeltDonorReservoir> subsurfaceMeltDonors;
    SeismicGroundMotionSample latestObserverGroundMotion{};
    double latestStrongestMagnitude = 0.0;
    std::uint64_t visualRevision = 0U;
    glm::dvec3 lastCatchUpRegionDirectionUnit{0.0, 1.0, 0.0};
    bool hasCaughtUpRegion = false;
    std::vector<std::uint64_t> newlyProcessedTectonicIdentifiers;
    bool openedProcessedCandidate = false;
};

[[nodiscard]] inline glm::dvec3 buildPerpendicularStrikeAxis(const glm::dvec3& normalUnit,
                                                             double azimuthRadians) noexcept {
    const glm::dvec3 reference = std::abs(normalUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 tangentFirst = glm::normalize(glm::cross(reference, normalUnit));
    const glm::dvec3 tangentSecond = glm::cross(normalUnit, tangentFirst);
    return glm::normalize(tangentFirst * std::cos(azimuthRadians) + tangentSecond * std::sin(azimuthRadians));
}

[[nodiscard]] SeismicStepRollbackSnapshot captureSeismicStepRollbackSnapshot(LiveSeismicSystem& system);

void restoreSeismicStepRollbackSnapshot(LiveSeismicSystem& system, const SeismicStepRollbackSnapshot& snapshot);

void commitSeismicStepProcessedCandidate(LiveSeismicSystem& system, const SeismicStepRollbackSnapshot& snapshot);

[[nodiscard]] LiveSeismicStepOutcome makeFailedSeismicStepOutcome(std::string errorMessage);

[[nodiscard]] LiveSeismicLedger& ensureMutableSeismicLedger(LiveSeismicSystem& system,
                                                            std::shared_ptr<LiveSeismicLedger>& mutableLedger);

[[nodiscard]] bool ledgerContainsFissureIdentifier(const LiveSeismicSystem& system,
                                                   const std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                                   std::uint64_t eventIdentifier) noexcept;

[[nodiscard]] bool ledgerContainsRockfallCarveIdentifier(const LiveSeismicSystem& system,
                                                         const std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                                         std::uint64_t eventIdentifier) noexcept;

[[nodiscard]] bool hasProcessedTectonicSeismicEvent(const LiveSeismicSystem& system,
                                                    std::uint64_t eventIdentifier) noexcept;

void recordProcessedTectonicSeismicEvent(LiveSeismicSystem& system, std::uint64_t eventIdentifier,
                                         SeismicStepRollbackSnapshot& rollbackSnapshot,
                                         SeismicHistoryBatchContext& batchContext);

[[nodiscard]] std::size_t ensureEarthquakeHistoryEventQueued(const LiveSeismicSystem& system,
                                                             const SeismicWaveEvent& wave,
                                                             LiveSeismicStepOutcome& outcome,
                                                             SeismicHistoryBatchContext& batchContext);

void bindNewlyActivatedWaveToBatch(LiveSeismicStepOutcome& outcome, std::size_t newlyActivatedWaveIndex,
                                   std::size_t waveBatchIndex);

[[nodiscard]] bool finalizeDirectHistoryLedgerCommit(LiveSeismicSystem& system, LiveSeismicStepOutcome& outcome,
                                                     const SeismicStepRollbackSnapshot& rollbackSnapshot,
                                                     SeismicHistoryBatchContext& batchContext,
                                                     simulation::history::CausalHistoryLedger* effectiveHistoryLedger,
                                                     std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                                     bool publishLedger, bool incrementVisualRevision);

void commitNearFieldBrittleFissureForWave(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                          const liveSurfaceTime::ExactLiveSurfaceTimestamp& ruptureTimestamp,
                                          const planetRun::Snapshot* snapshot,
                                          const surfaceExplorer::SurfaceRelief& relief,
                                          const glm::dvec3& targetDirectionUnit,
                                          const LocalCrustalElasticProperties& elasticProperties,
                                          double atmosphericPressureScale,
                                          std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                          LiveSeismicStepOutcome& outcome, SeismicHistoryBatchContext& batchContext);

void commitNearFieldRockfallForWave(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                    const liveSurfaceTime::ExactLiveSurfaceTimestamp& triggerTimestamp,
                                    const surfaceExplorer::SurfaceRelief* relief, CoseismicRockfallSpawnResult rockfall,
                                    std::shared_ptr<LiveSeismicLedger>& mutableLedger, LiveSeismicStepOutcome& outcome,
                                    SeismicHistoryBatchContext& batchContext);

void evaluateCausalNearFieldFailuresForWave(LiveSeismicSystem& system, SeismicWaveEvent& wave,
                                            const liveSurfaceTime::ExactLiveSurfaceTimestamp& previousTimestamp,
                                            const liveSurfaceTime::ExactLiveSurfaceTimestamp& targetTimestamp,
                                            const planetRun::Snapshot* snapshot,
                                            const surfaceExplorer::SurfaceRelief& relief,
                                            double atmosphericPressureScale,
                                            std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                            LiveSeismicStepOutcome& outcome, SeismicHistoryBatchContext& batchContext);

void advanceRockfallBouldersAndPlumes(LiveSeismicSystem& system,
                                      const liveSurfaceTime::ExactLiveSurfaceTimestamp& evaluationTimestamp,
                                      const surfaceExplorer::SurfaceRelief* relief,
                                      std::shared_ptr<LiveSeismicLedger>& mutableLedger,
                                      LiveSeismicStepOutcome& outcome, SeismicHistoryBatchContext& batchContext);

} // namespace derivean::engine::seismicMechanics::detail
