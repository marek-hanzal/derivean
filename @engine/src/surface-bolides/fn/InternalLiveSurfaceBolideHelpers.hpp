#pragma once

#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace derivean::engine::surfaceBolides::detail {

inline constexpr double bolideSpaceEquilibriumTemperatureKelvin = 278.0;

[[nodiscard]] inline bool hasProcessedEvent(const LiveSurfaceBolideSystem& system,
                                            std::uint64_t eventIdentifier) noexcept {
    return system.processedImpactEventIdentifierIndex.contains(eventIdentifier);
}

inline void recordProcessedImpactEvent(LiveSurfaceBolideSystem& system, std::uint64_t eventIdentifier) {
    if (system.processedImpactEventIdentifierIndex.insert(eventIdentifier).second) {
        if (!system.processedImpactEventIdentifiers.append(eventIdentifier)) {
            return;
        }
    }
}

[[nodiscard]] inline bool hasActiveIncomingEvent(const LiveSurfaceBolideSystem& system,
                                                 std::uint64_t eventIdentifier) noexcept {
    return std::ranges::any_of(system.incomingBolides, [&](const ActiveIncomingBolide& entry) noexcept {
        return entry.forecast.eventIdentifier == eventIdentifier;
    });
}

[[nodiscard]] inline double resolveSafeAtmosphericScaleHeightMeters(double scaleHeightMeters) noexcept {
    return (std::isfinite(scaleHeightMeters) && scaleHeightMeters > 0.0)
               ? std::clamp(scaleHeightMeters, 100.0, 250'000.0)
               : 8'400.0;
}

[[nodiscard]] inline double computeSurfaceDistanceMeters(const glm::dvec3& firstDirectionUnit,
                                                         const core::Vector3Double& secondDirectionUnit,
                                                         double planetRadiusMeters) noexcept {
    const double firstLength = glm::length(firstDirectionUnit);
    if (!(firstLength > 1.0e-6)) {
        return std::numeric_limits<double>::infinity();
    }
    const glm::dvec3 normalizedFirst = firstDirectionUnit / firstLength;
    const glm::dvec3 second{secondDirectionUnit.coordinateX, secondDirectionUnit.coordinateY,
                            secondDirectionUnit.coordinateZ};
    const double secondLength = glm::length(second);
    if (!(secondLength > 1.0e-6)) {
        return std::numeric_limits<double>::infinity();
    }
    const double dotProduct = std::clamp(glm::dot(normalizedFirst, second / secondLength), -1.0, 1.0);
    return std::max(planetRadiusMeters, 10'000.0) * std::acos(dotProduct);
}

[[nodiscard]] inline regionalCrustCascade::RegionalCascadeSamplingOptions makeNonBlockingHorizonSamplingOptions(
    double surfaceDistanceMeters) noexcept {
    return regionalCrustCascade::RegionalCascadeSamplingOptions{
        .anchorDistanceMeters = std::max(surfaceDistanceMeters, activeBolideAuthoritativeDetailRangeMeters),
        .forceAuthoritativeStageB = false,
        .allowNonBlockingVisualFallback = true,
        .allowStageCVisualDetail = false,
    };
}

struct LiveBolideStepMutationState {
    std::shared_ptr<LiveBolideCraterLedger> mutableLedger;
    bool ledgerGeometryModified = false;
    std::uint32_t bolideEventSequence = 0U;
    std::uint32_t depositionEventSequence = 0U;

    [[nodiscard]] LiveBolideCraterLedger& ensureMutableLedger(const LiveSurfaceBolideSystem& system) {
        if (!mutableLedger) {
            mutableLedger = system.craterLedger ? std::make_shared<LiveBolideCraterLedger>(*system.craterLedger)
                                                : std::make_shared<LiveBolideCraterLedger>();
        }
        return *mutableLedger;
    }
};

struct CommittedBolideCraterHandle {
    std::optional<std::size_t> craterLedgerIndex;
    std::size_t craterBatchIndex = simulation::history::noLocalCauseEventIndex;
};

[[nodiscard]] double evaluateIncomingBolideInstantaneousSpeedMetersPerSecond(
    const ActiveIncomingBolide& bolide, double remainingSeconds, double surfaceGravityMetersPerSecondSquared) noexcept;

[[nodiscard]] double evaluateApproachHeatingTemperatureKelvin(double altitudeAboveGroundMeters,
                                                              double instantaneousSpeedMetersPerSecond,
                                                              double atmosphericPressureScale,
                                                              double atmosphericScaleHeightMeters,
                                                              double surfaceGravityMetersPerSecondSquared,
                                                              double radiativeEmissivity) noexcept;

void activateForecastedBolidesInHorizon(
    LiveSurfaceBolideSystem& system, const ExactBolideTimestamp& targetTimestamp, double totalDeltaSeconds,
    const surfaceExplorer::SurfaceRelief& relief,
    const simulation::crustalImpacts::LocalImpactTargetProperties& defaultTarget,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog, const glm::dvec3& normalizedObserver,
    double atmosphericPressureScale, std::uint64_t effectiveWatchIdentifier,
    const std::function<simulation::crustalImpacts::LocalImpactTargetProperties(const core::Vector3Double&)>&
        sampleTargetAtDirection);

[[nodiscard]] std::vector<ActiveBallisticEjectaVoxel> buildSurvivingMeteoriteDepositedBoulders(
    const ActiveIncomingBolide& bolide, double planetRadiusMeters, double ambientKelvin,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog, std::size_t bolideEntryBatchIndex);

void applyCommittedBolideHistoryBindings(LiveBolideCraterLedger* mutableLedger,
                                         std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxels,
                                         LiveSurfaceBolideStepOutcome& outcome,
                                         const simulation::history::CommittedEventBatchResult& committedBatch);

[[nodiscard]] std::optional<std::string> commitBolideDepositedEjectaVoxel(const LiveSurfaceBolideSystem& system,
                                                                          LiveBolideStepMutationState& mutationState,
                                                                          LiveSurfaceBolideStepOutcome& outcome,
                                                                          const ActiveBallisticEjectaVoxel& voxel);

[[nodiscard]] std::expected<CommittedBolideCraterHandle, std::string> commitBolideImpactCraterEdit(
    const LiveSurfaceBolideSystem& system, const ActiveIncomingBolide& bolide, double ambientKelvin,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    const simulation::history::CarrierReference& impactSurfaceTileCarrier, std::size_t bolideEntryBatchIndex,
    std::size_t impactEventRecordIndex, surfaceExplorer::SurfaceRelief& effectiveRelief,
    LiveBolideStepMutationState& mutationState, LiveSurfaceBolideStepOutcome& outcome,
    LiveBolideImpactEventRecord& impactRecordInOut);

void conserveCraterAndDiscreteEjectaVolume(LiveSurfaceBolideSystem& system, const ActiveIncomingBolide& bolide,
                                           std::size_t firstSpawnedIndex, std::size_t spawnedEndIndex,
                                           std::size_t createdCraterLedgerIndex,
                                           LiveBolideStepMutationState& mutationState,
                                           LiveSurfaceBolideStepOutcome& outcome);

[[nodiscard]] std::optional<std::string> resolveImpactedSurfaceBolideEvent(
    LiveSurfaceBolideSystem& system, ActiveIncomingBolide& bolide, const glm::dvec3& normalizedObserver,
    const simulation::crustalImpacts::LocalImpactTargetProperties& defaultTarget,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    surfaceExplorer::SurfaceRelief& effectiveRelief, LiveBolideStepMutationState& mutationState,
    LiveSurfaceBolideStepOutcome& outcome, std::optional<std::vector<ActiveBallisticEjectaVoxel>>& prePruneEjectaBackup,
    std::vector<ActiveBallisticEjectaVoxel>& newlyLandedLiquidMeteorites);

[[nodiscard]] std::optional<std::string> advanceLiveBolideEjectaVoxels(
    LiveSurfaceBolideSystem& system, const surfaceExplorer::SurfaceRelief& effectiveRelief,
    LiveBolideStepMutationState& mutationState, LiveSurfaceBolideStepOutcome& outcome,
    std::vector<ActiveBallisticEjectaVoxel>& newlyLandedLiquidMeteorites);

void compactActiveEjectaAndRemapLiquidPackets(std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxels,
                                              std::vector<LandedLiquidEjectaPacket>& landedPackets);

void settleAirborneBolideEjectaIntoLedger(LiveSurfaceBolideSystem& system, const ExactBolideTimestamp& safeTimestamp,
                                          LiveSurfaceBolideStepOutcome* settledOutcomeOut);

} // namespace derivean::engine::surfaceBolides::detail
