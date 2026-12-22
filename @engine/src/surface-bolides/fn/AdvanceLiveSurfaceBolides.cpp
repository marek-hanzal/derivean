// Cohesive Day-Time bolide flight & closed-form ballistic ejecta integrator (1,068 lines): enforces strict 250 km
// observer horizon gating, zero-rotation local voxel grid alignment, Maxwell (1977) quantized excavation ramps,
// liquid-impact & liquid-landing conservation handoff, closed-form gravity parabolas, and Stefan-Boltzmann cooling.
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceBolides {
namespace {

using namespace simulation::crustalImpacts;

[[nodiscard]] bool hasProcessedEvent(const LiveSurfaceBolideSystem& system, std::uint64_t eventIdentifier) noexcept {
    return system.processedImpactEventIdentifierIndex.contains(eventIdentifier);
}

void recordProcessedImpactEvent(LiveSurfaceBolideSystem& system, std::uint64_t eventIdentifier) {
    if (system.processedImpactEventIdentifierIndex.insert(eventIdentifier).second) {
        static_cast<void>(system.processedImpactEventIdentifiers.append(eventIdentifier));
    }
}

[[nodiscard]] bool hasActiveIncomingEvent(const LiveSurfaceBolideSystem& system,
                                          std::uint64_t eventIdentifier) noexcept {
    return std::ranges::any_of(system.incomingBolides, [&](const ActiveIncomingBolide& entry) noexcept {
        return entry.forecast.eventIdentifier == eventIdentifier;
    });
}

[[nodiscard]] double computeSurfaceDistanceMeters(const glm::dvec3& firstDirectionUnit,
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

[[nodiscard]] regionalCrustCascade::RegionalCascadeSamplingOptions makeNonBlockingHorizonSamplingOptions(
    double surfaceDistanceMeters) noexcept {
    return regionalCrustCascade::RegionalCascadeSamplingOptions{
        .anchorDistanceMeters = std::max(surfaceDistanceMeters, activeBolideAuthoritativeDetailRangeMeters),
        .forceAuthoritativeStageB = false,
        .allowNonBlockingVisualFallback = true,
        .allowStageCVisualDetail = false,
    };
}

[[nodiscard]] double evaluateApproachHeatingTemperatureKelvin(double leadTimeSeconds, double impactSpeedMetersPerSecond,
                                                              double atmosphericPressureScale) noexcept {
    // High-visibility thermal ramp across the 30-90 s space approach (1,350-2,400 K feeding HDR bloom).
    const double approachProgress =
        1.0 - evaluateCubicSmoothstep(0.0, localBolideApproachVisibilitySeconds, std::max(leadTimeSeconds, 0.0));
    const double finalApproachProgress =
        1.0 - evaluateCubicSmoothstep(0.0, localBolideWatchLeadTimeSeconds, std::max(leadTimeSeconds, 0.0));
    const double speedScale = std::clamp(impactSpeedMetersPerSecond / 18'000.0, 0.75, 1.5);
    const double vacuumBaseKelvin = 1'350.0 + 350.0 * approachProgress + 650.0 * finalApproachProgress * speedScale;
    const double atmosphericEntryBoostKelvin = atmosphericPressureScale > 0.0
                                                   ? (650.0 * std::min(atmosphericPressureScale, 2.0) *
                                                      finalApproachProgress * finalApproachProgress * speedScale)
                                                   : 0.0;
    return std::clamp(vacuumBaseKelvin + atmosphericEntryBoostKelvin, 1'350.0, 2'600.0);
}

void applyCommittedBolideHistoryBindings(LiveBolideCraterLedger* mutableLedger,
                                         std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxels,
                                         LiveSurfaceBolideStepOutcome& outcome,
                                         const simulation::history::CommittedEventBatchResult& committedBatch) {
    const auto resolveIdentifier = [&](std::size_t batchIndex) noexcept -> std::uint64_t {
        return batchIndex < committedBatch.assignedEventIdentifiers.size()
                   ? committedBatch.assignedEventIdentifiers[batchIndex]
                   : simulation::history::invalidHistoryEventIdentifier;
    };
    for (const LiveBolideHistoryBinding& binding : outcome.pendingHistoryBindings) {
        const std::uint64_t assignedIdentifier = resolveIdentifier(binding.batchEntryIndex);
        const std::uint64_t causeIdentifier =
            binding.causeBatchEntryIndex != simulation::history::noLocalCauseEventIndex
                ? resolveIdentifier(binding.causeBatchEntryIndex)
                : simulation::history::invalidHistoryEventIdentifier;
        if (binding.targetKind == LiveBolideHistoryBindingTargetKind::ImpactEventRecord) {
            if (binding.targetIndex < outcome.newlyImpactedEvents.size()) {
                outcome.newlyImpactedEvents[binding.targetIndex].bolideHistoryEventIdentifier = assignedIdentifier;
            }
        } else if (binding.targetKind == LiveBolideHistoryBindingTargetKind::CraterEdit) {
            if (mutableLedger != nullptr && binding.targetIndex < mutableLedger->craters.size()) {
                auto& committedCrater = mutableLedger->craters[binding.targetIndex];
                committedCrater.historyEventIdentifier = assignedIdentifier;
                committedCrater.causeEventIdentifier = causeIdentifier;
            }
            if (binding.newlyImpactedCraterIndex < outcome.newlyImpactedCraters.size()) {
                outcome.newlyImpactedCraters[binding.newlyImpactedCraterIndex].historyEventIdentifier =
                    assignedIdentifier;
                outcome.newlyImpactedCraters[binding.newlyImpactedCraterIndex].causeEventIdentifier = causeIdentifier;
            }
            if (binding.newlyImpactedEventIndex < outcome.newlyImpactedEvents.size() &&
                outcome.newlyImpactedEvents[binding.newlyImpactedEventIndex].craterEdit.has_value()) {
                outcome.newlyImpactedEvents[binding.newlyImpactedEventIndex].craterEdit->historyEventIdentifier =
                    assignedIdentifier;
                outcome.newlyImpactedEvents[binding.newlyImpactedEventIndex].craterEdit->causeEventIdentifier =
                    causeIdentifier;
            }
        } else if (binding.targetKind == LiveBolideHistoryBindingTargetKind::DepositedPatch) {
            if (mutableLedger != nullptr && binding.targetIndex < mutableLedger->depositedVoxelPatches.size()) {
                auto& committedPatch = mutableLedger->depositedVoxelPatches[binding.targetIndex];
                if (committedPatch.historyEventIdentifier == simulation::history::invalidHistoryEventIdentifier) {
                    committedPatch.historyEventIdentifier = assignedIdentifier;
                }
                if (committedPatch.causeEventIdentifier == simulation::history::invalidHistoryEventIdentifier &&
                    causeIdentifier != simulation::history::invalidHistoryEventIdentifier) {
                    committedPatch.causeEventIdentifier = causeIdentifier;
                }
            }
        }
    }
    for (ActiveBallisticEjectaVoxel& ejecta : ejectaVoxels) {
        if (ejecta.pendingLocalCauseBatchIndex != simulation::history::noLocalCauseEventIndex) {
            const std::uint64_t resolvedCause = resolveIdentifier(ejecta.pendingLocalCauseBatchIndex);
            if (resolvedCause != simulation::history::invalidHistoryEventIdentifier) {
                ejecta.causeHistoryEventIdentifier = resolvedCause;
            }
            ejecta.pendingLocalCauseBatchIndex = simulation::history::noLocalCauseEventIndex;
        }
    }
}

[[nodiscard]] std::uint32_t resolveImpactHostCellIndex(const surfaceExplorer::SurfaceRelief& relief,
                                                       const glm::dvec3& directionUnit) noexcept {
    if (relief.planetaryCells && relief.planetaryCells->grid && relief.planetaryCells->grid->totalCellCount > 0U) {
        return world::voronoiSphere::locateVoronoiCell(*relief.planetaryCells->grid,
                                                       {directionUnit.x, directionUnit.y, directionUnit.z});
    }
    return 0U;
}

} // namespace

void synchronizeLiveSurfaceBolideSystem(LiveSurfaceBolideSystem& system, std::uint64_t runIdentity,
                                        std::uint64_t matterRevision, std::uint64_t planetSeed,
                                        double planetRadiusMeters, double surfaceGravityMetersPerSecondSquared,
                                        double escapeVelocityMetersPerSecond,
                                        const ExactBolideTimestamp& currentTimestamp,
                                        const ExactBolideTimestamp& committedBombardmentTimestamp) {
    const bool runOrRevisionChanged =
        !system.initialized || system.sourceRunIdentity != runIdentity || system.sourceMatterRevision != matterRevision;
    const double deltaFromCurrent =
        system.initialized ? bolideTimestampDifferenceSeconds(currentTimestamp, system.currentTimestamp) : 0.0;
    const bool clockJumped = !runOrRevisionChanged && (deltaFromCurrent < -1.0e-3 || deltaFromCurrent > 120.0);
    const ExactBolideTimestamp safeTimestamp =
        currentTimestamp.wholeSeconds < 0 ? ExactBolideTimestamp{0, 0.0} : currentTimestamp;

    if (runOrRevisionChanged) {
        const bool sameRun = system.initialized && system.sourceRunIdentity == runIdentity;
        system.sourceRunIdentity = runIdentity;
        system.sourceMatterRevision = matterRevision;
        system.planetSeed = planetSeed;
        system.planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
        system.surfaceGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
        system.escapeVelocityMetersPerSecond = std::max(escapeVelocityMetersPerSecond, 100.0);
        system.currentTimestamp = safeTimestamp;
        system.incomingBolides.clear();
        system.ejectaVoxels.clear();
        if (!sameRun) {
            system.forcedWatchEventIdentifier = 0U;
            system.processedImpactEventIdentifiers.clear();
            system.processedImpactEventIdentifierIndex.clear();
            system.craterLedger.reset();
        } else if (system.craterLedger && hasActiveLiveBolideCraters(system.craterLedger.get())) {
            const auto reconciled = reconcileLiveBolideCraterLedgerWithCommittedBombardment(
                system.craterLedger, committedBombardmentTimestamp);
            if (reconciled) {
                auto updatedLedger = std::make_shared<LiveBolideCraterLedger>(*reconciled);
                updatedLedger->currentTimestamp = system.currentTimestamp;
                system.craterLedger = std::move(updatedLedger);
            } else {
                system.craterLedger.reset();
            }
        }
        system.initialized = true;
        ++system.visualRevision;
        return;
    }

    system.planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    system.surfaceGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    system.escapeVelocityMetersPerSecond = std::max(escapeVelocityMetersPerSecond, 100.0);
    if (clockJumped) {
        system.currentTimestamp = safeTimestamp;
        system.forcedWatchEventIdentifier = 0U;
        system.incomingBolides.clear();
        system.ejectaVoxels.clear();
        if (system.craterLedger) {
            auto updatedLedger = std::make_shared<LiveBolideCraterLedger>(*system.craterLedger);
            updatedLedger->currentTimestamp = system.currentTimestamp;
            system.craterLedger = std::move(updatedLedger);
        }
        ++system.visualRevision;
    }
}

// Exact 2-body central-gravity backward RK4 integration from terminal impact (r_imp, v_imp) over remainingSeconds >= 0.
// Forward ODE: dr/dt = v, dv/dt = -mu * r / |r|^3 (accelerates strictly DOWNWARD toward planet center: a . n < 0).
// Backward ODE in tau = t_imp - t: dr/dtau = -v, dv/dtau = +mu * r / |r|^3.
glm::dvec3 evaluateIncomingBolideWorldPositionMeters(const ActiveIncomingBolide& bolide,
                                                     const ExactBolideTimestamp& timestamp,
                                                     double surfaceGravityMetersPerSecondSquared) noexcept {
    const double remainingSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, timestamp));
    if (!(remainingSeconds > 0.0)) {
        return bolide.impactGroundWorldPositionMeters;
    }
    // Atmospherically decelerated ground-reaching bolides cannot be integrated backward with drag-free vacuum gravity
    // (a low terminal speed would reverse below ground under -0.5*g*tau^2). Integrate the exact C^infinity monotonic
    // braking velocity profile v(tau) = v_entry - (v_entry - v_terminal) * exp(-tau / tau_brake) along the approach ray
    // so altitude stays strictly positive and monotonically decreasing across all tau > 0 while landing at v_terminal.
    if (!bolide.forecast.airburstOccurred && bolide.forecast.atmosphericEntryEvaluated &&
        bolide.forecast.surfaceImpactSpeedMetersPerSecond < 0.999 * bolide.forecast.impactSpeedMetersPerSecond) {
        const double entrySpeed = std::max(bolide.forecast.impactSpeedMetersPerSecond, 1.0);
        const double terminalSpeed = std::clamp(bolide.forecast.surfaceImpactSpeedMetersPerSecond, 10.0, entrySpeed);
        const double velocityLength = glm::length(bolide.impactVelocityWorldMetersPerSecond);
        const glm::dvec3 velocityDirection = velocityLength > 1.0e-6
                                                 ? (bolide.impactVelocityWorldMetersPerSecond / velocityLength)
                                                 : glm::dvec3{0.0, -1.0, 0.0};
        constexpr double atmosphericBrakingTimescaleSeconds = 3.0;
        const double brakingDecayFactor = -std::expm1(-remainingSeconds / atmosphericBrakingTimescaleSeconds);
        const double travelDistanceMeters = entrySpeed * remainingSeconds - (entrySpeed - terminalSpeed) *
                                                                                atmosphericBrakingTimescaleSeconds *
                                                                                brakingDecayFactor;
        return bolide.impactGroundWorldPositionMeters - velocityDirection * travelDistanceMeters;
    }
    const double safeGravity = std::max(surfaceGravityMetersPerSecondSquared, 0.0);
    if (!(safeGravity > 0.0)) {
        return bolide.impactGroundWorldPositionMeters - bolide.impactVelocityWorldMetersPerSecond * remainingSeconds;
    }
    const double impactRadiusMeters = glm::length(bolide.impactGroundWorldPositionMeters);
    if (!(impactRadiusMeters > 100.0)) {
        const glm::dvec3 normalUnit{bolide.forecast.impactDirectionUnit.coordinateX,
                                    bolide.forecast.impactDirectionUnit.coordinateY,
                                    bolide.forecast.impactDirectionUnit.coordinateZ};
        const glm::dvec3 downwardGravityVector = -safeGravity * normalUnit;
        return bolide.impactGroundWorldPositionMeters - bolide.impactVelocityWorldMetersPerSecond * remainingSeconds +
               0.5 * downwardGravityVector * (remainingSeconds * remainingSeconds);
    }

    const double gravitationalParameter = safeGravity * impactRadiusMeters * impactRadiusMeters;
    const auto computeBackwardAcceleration = [gravitationalParameter](const glm::dvec3& positionMeters) noexcept {
        const double radiusSquared = std::max(glm::dot(positionMeters, positionMeters), 1.0);
        const double inverseRadiusCubed = 1.0 / (radiusSquared * std::sqrt(radiusSquared));
        return positionMeters * (gravitationalParameter * inverseRadiusCubed);
    };

    const int stepCount = std::clamp(static_cast<int>(std::ceil(remainingSeconds / 5.0)), 1, 64);
    const double substepSeconds = remainingSeconds / static_cast<double>(stepCount);
    glm::dvec3 positionMeters = bolide.impactGroundWorldPositionMeters;
    glm::dvec3 velocityMetersPerSecond = bolide.impactVelocityWorldMetersPerSecond;
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        const glm::dvec3 k1Position = -velocityMetersPerSecond;
        const glm::dvec3 k1Velocity = computeBackwardAcceleration(positionMeters);

        const glm::dvec3 midPosition1 = positionMeters + 0.5 * substepSeconds * k1Position;
        const glm::dvec3 midVelocity1 = velocityMetersPerSecond + 0.5 * substepSeconds * k1Velocity;
        const glm::dvec3 k2Position = -midVelocity1;
        const glm::dvec3 k2Velocity = computeBackwardAcceleration(midPosition1);

        const glm::dvec3 midPosition2 = positionMeters + 0.5 * substepSeconds * k2Position;
        const glm::dvec3 midVelocity2 = velocityMetersPerSecond + 0.5 * substepSeconds * k2Velocity;
        const glm::dvec3 k3Position = -midVelocity2;
        const glm::dvec3 k3Velocity = computeBackwardAcceleration(midPosition2);

        const glm::dvec3 endPosition = positionMeters + substepSeconds * k3Position;
        const glm::dvec3 endVelocity = velocityMetersPerSecond + substepSeconds * k3Velocity;
        const glm::dvec3 k4Position = -endVelocity;
        const glm::dvec3 k4Velocity = computeBackwardAcceleration(endPosition);

        positionMeters += (substepSeconds / 6.0) * (k1Position + 2.0 * k2Position + 2.0 * k3Position + k4Position);
        velocityMetersPerSecond +=
            (substepSeconds / 6.0) * (k1Velocity + 2.0 * k2Velocity + 2.0 * k3Velocity + k4Velocity);
    }
    return positionMeters;
}

void activateIncomingBolideForForecast(LiveSurfaceBolideSystem& system, const UpcomingBolideForecast& forecast,
                                       const surfaceExplorer::SurfaceRelief& relief, double atmosphericPressureScale,
                                       bool allowNonBlockingReliefFallback) {
    if (hasProcessedEvent(system, forecast.eventIdentifier) ||
        hasActiveIncomingEvent(system, forecast.eventIdentifier)) {
        return;
    }
    const glm::dvec3 normalUnit =
        glm::normalize(glm::dvec3{forecast.impactDirectionUnit.coordinateX, forecast.impactDirectionUnit.coordinateY,
                                  forecast.impactDirectionUnit.coordinateZ});
    const auto nonBlockingOptions = makeNonBlockingHorizonSamplingOptions(activeBolideSimulationRangeMeters);
    const regionalCrustCascade::RegionalCascadeSamplingOptions* samplingOptions =
        allowNonBlockingReliefFallback ? &nonBlockingOptions : nullptr;
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    double continuousElevationMeters = 0.0;
    const auto surfaceSample = surfaceExplorer::sampleSurfaceReliefWithHint(
        relief, normalUnit, triangleHint, &continuousElevationMeters, samplingOptions);
    const double groundElevationMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(surfaceSample.column);
    // Airbursting bolides terminate physically aloft at airburstAltitudeMeters rather than flying down to altitude 0 m.
    const double terminalAltitudeMeters =
        forecast.airburstOccurred ? std::max(forecast.airburstAltitudeMeters, 0.0) : 0.0;
    const glm::dvec3 impactGroundWorldPositionMeters =
        normalUnit * (system.planetRadiusMeters + groundElevationMeters + terminalAltitudeMeters);

    core::Vector3Double downrangeCore{};
    core::Vector3Double crossrangeCore{};
    computeImpactDownrangeAxes(forecast.impactDirectionUnit, forecast.impactAzimuthRadians, downrangeCore,
                               crossrangeCore);
    const glm::dvec3 downrangeUnit{downrangeCore.coordinateX, downrangeCore.coordinateY, downrangeCore.coordinateZ};
    const glm::dvec3 velocityDirection = glm::normalize(downrangeUnit * std::cos(forecast.impactAngleRadians) -
                                                        normalUnit * std::sin(forecast.impactAngleRadians));

    const auto chartAnchor = resolvePlanetFixedVoxelGridAnchor(normalUnit, system.planetRadiusMeters);
    const glm::quat gridWorldOrientation =
        computeVoxelGridWorldOrientation(chartAnchor.east, chartAnchor.up, chartAnchor.south);
    const double leadTimeSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(forecast.impactTimestamp, system.currentTimestamp));
    const double clampedAtmosphericPressureScale = std::max(atmosphericPressureScale, 0.0);
    const BolideMeteoriteProfile meteoriteProfile =
        describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(forecast));

    ActiveIncomingBolide entry{
        .forecast = forecast,
        .impactGroundWorldPositionMeters = impactGroundWorldPositionMeters,
        .impactVelocityWorldMetersPerSecond = velocityDirection * forecast.impactSpeedMetersPerSecond,
        .currentWorldPositionMeters = impactGroundWorldPositionMeters,
        .spinAxisUnit = {0.0, 1.0, 0.0},
        .spinRateRadiansPerSecond = 0.0,
        .voxelGridOrientation = gridWorldOrientation,
        .groundElevationMeters = groundElevationMeters,
        .surfaceTemperatureKelvin = evaluateApproachHeatingTemperatureKelvin(
            leadTimeSeconds, forecast.impactSpeedMetersPerSecond, clampedAtmosphericPressureScale),
        .atmosphericPressureScale = clampedAtmosphericPressureScale,
        .voxelMatteAlbedoRgb = meteoriteProfile.matteAlbedoRgb,
        .clusterVoxels =
            buildBolideClusterVoxels(system.planetSeed ^ forecast.eventIdentifier, forecast.projectileDiameterMeters),
        .usesAuthoritativeRelief = !allowNonBlockingReliefFallback,
        .impacted = false,
    };
    entry.currentWorldPositionMeters = evaluateIncomingBolideWorldPositionMeters(
        entry, system.currentTimestamp, system.surfaceGravityMetersPerSecondSquared);
    system.incomingBolides.push_back(std::move(entry));
    ++system.visualRevision;
}

LiveSurfaceBolideStepOutcome advanceLiveSurfaceBolideSystem(
    LiveSurfaceBolideSystem& system, const ExactBolideTimestamp& targetTimestamp,
    const surfaceExplorer::SurfaceRelief& relief, const LocalImpactTargetProperties& defaultTarget,
    const BolideSpeciesCatalog& speciesCatalog, const glm::dvec3& observerDirectionUnit,
    double atmosphericPressureScale, std::uint64_t forcedWatchEventIdentifier,
    simulation::history::CausalHistoryLedger* historyLedger,
    const std::function<simulation::crustalImpacts::LocalImpactTargetProperties(const core::Vector3Double&)>&
        sampleTargetAtDirection) {
    LiveSurfaceBolideStepOutcome outcome{};
    const double totalDeltaSeconds = bolideTimestampDifferenceSeconds(targetTimestamp, system.currentTimestamp);
    if (!system.initialized || !(totalDeltaSeconds > 0.0)) {
        return outcome;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;

    const std::uint64_t effectiveWatchIdentifier =
        forcedWatchEventIdentifier != 0U ? forcedWatchEventIdentifier : system.forcedWatchEventIdentifier;
    const double observerLength = glm::length(observerDirectionUnit);
    const glm::dvec3 normalizedObserver =
        observerLength > 1.0e-6 ? (observerDirectionUnit / observerLength) : glm::dvec3{0.0, 1.0, 0.0};

    // Strict observer spatial horizon gate: only forecast and activate bolides within <= 250 km (or watched).
    const BolideForecastQuery scanQuery{
        .planetSeed = system.planetSeed,
        .startTimestamp = system.currentTimestamp,
        .lookaheadDurationSeconds = totalDeltaSeconds + localBolideApproachVisibilitySeconds,
        .maximumForecastCount = 16U,
        .planetRadiusMeters = system.planetRadiusMeters,
        .surfaceGravityMetersPerSecondSquared = system.surfaceGravityMetersPerSecondSquared,
        .escapeVelocityMetersPerSecond = system.escapeVelocityMetersPerSecond,
        .speciesCatalog = speciesCatalog,
        .defaultTargetProperties = defaultTarget,
        .sampleTargetAtDirection = sampleTargetAtDirection,
        .filterByObserverRange = true,
        .observerDirectionUnit = {normalizedObserver.x, normalizedObserver.y, normalizedObserver.z},
        .maximumObserverSurfaceRangeMeters = activeBolideSimulationRangeMeters,
        .forcedWatchEventIdentifier = effectiveWatchIdentifier,
    };
    const auto upcomingEvents = forecastUpcomingBolideImpacts(scanQuery);
    const ExactBolideTimestamp activationHorizon =
        advanceBolideTimestamp(targetTimestamp, localBolideApproachVisibilitySeconds);
    for (const auto& forecast : upcomingEvents) {
        if (!(forecast.impactTimestamp <= activationHorizon)) {
            continue;
        }
        const bool isWatched = effectiveWatchIdentifier != 0U && forecast.eventIdentifier == effectiveWatchIdentifier;
        const double surfaceDistanceMeters =
            computeSurfaceDistanceMeters(normalizedObserver, forecast.impactDirectionUnit, system.planetRadiusMeters);
        if (!isWatched && surfaceDistanceMeters > activeBolideSimulationRangeMeters) {
            continue;
        }
        const bool useNonBlockingFallback =
            !isWatched && surfaceDistanceMeters > activeBolideAuthoritativeDetailRangeMeters;
        activateIncomingBolideForForecast(system, forecast, relief, atmosphericPressureScale, useNonBlockingFallback);
    }

    const auto computeThermalBucketIndex = [](const ExactBolideTimestamp& timestamp) noexcept -> std::int64_t {
        return static_cast<std::int64_t>(
            std::floor(timestamp.approximateTotalSeconds() / craterFloorThermalCoolingBucketSeconds));
    };
    const ExactBolideTimestamp previousTimestamp = system.currentTimestamp;
    const std::int64_t previousThermalBucket = computeThermalBucketIndex(previousTimestamp);
    const bool wasWarmBeforeStep = anyLiveBolideCraterVisiblyIncandescent(system.craterLedger.get(), previousTimestamp);
    system.currentTimestamp = targetTimestamp;

    std::shared_ptr<LiveBolideCraterLedger> mutableLedger;
    surfaceExplorer::SurfaceRelief effectiveRelief = relief;
    bool ledgerGeometryModified = false;
    const auto ensureMutableLedger = [&]() -> LiveBolideCraterLedger& {
        if (!mutableLedger) {
            mutableLedger = system.craterLedger ? std::make_shared<LiveBolideCraterLedger>(*system.craterLedger)
                                                : std::make_shared<LiveBolideCraterLedger>();
        }
        return *mutableLedger;
    };

    std::uint32_t bolideEventSequence = 0U;
    std::uint32_t depositionEventSequence = 0U;
    const std::size_t initialEjectaCount = system.ejectaVoxels.size();
    std::optional<std::vector<ActiveBallisticEjectaVoxel>> prePruneEjectaBackup;
    const bool openedProcessedCandidate = !system.processedImpactEventIdentifiers.hasActiveCandidate();
    if (openedProcessedCandidate) {
        system.processedImpactEventIdentifiers.beginCandidate();
    }
    std::vector<std::uint64_t> processedIdentifiersThisStep;
    std::vector<std::size_t> impactedIncomingIndices;
    const auto abortMandatoryWrite = [&](std::string errorMessage) -> LiveSurfaceBolideStepOutcome {
        for (const std::size_t incomingIndex : impactedIncomingIndices) {
            if (incomingIndex < system.incomingBolides.size()) {
                system.incomingBolides[incomingIndex].impacted = false;
            }
        }
        for (const std::uint64_t identifier : processedIdentifiersThisStep) {
            system.processedImpactEventIdentifierIndex.erase(identifier);
        }
        if (openedProcessedCandidate) {
            system.processedImpactEventIdentifiers.rollbackCandidate();
        }
        if (prePruneEjectaBackup.has_value()) {
            system.ejectaVoxels = std::move(*prePruneEjectaBackup);
        } else if (system.ejectaVoxels.size() > initialEjectaCount) {
            system.ejectaVoxels.resize(initialEjectaCount);
        }
        system.currentTimestamp = previousTimestamp;
        LiveSurfaceBolideStepOutcome failedOutcome{};
        failedOutcome.mandatoryWriteFailed = true;
        failedOutcome.historyCommitError = std::move(errorMessage);
        return failedOutcome;
    };

    const auto commitDepositedEjectaVoxel = [&](const ActiveBallisticEjectaVoxel& voxel) -> std::optional<std::string> {
        auto& ledger = ensureMutableLedger();
        const auto deposited = commitLandedVoxelIntoDepositedPatchChannelWithBatch(
            ledger.depositedVoxelPatches, voxel, system.planetRadiusMeters, &outcome.pendingHistoryEvents,
            system.sourceRunIdentity, simulation::history::HistoryDomainKind::SurfaceBolides,
            simulation::history::HistoryEventKind::EjectaDeposition, ++depositionEventSequence);
        if (!deposited) {
            return deposited.error();
        }
        if (deposited->emittedHistoryEvent) {
            outcome.pendingHistoryBindings.push_back(LiveBolideHistoryBinding{
                .targetKind = LiveBolideHistoryBindingTargetKind::DepositedPatch,
                .batchEntryIndex = deposited->historyBatchIndex,
                .causeBatchEntryIndex = voxel.pendingLocalCauseBatchIndex,
                .targetIndex = deposited->patchIndex,
            });
        }
        ledgerGeometryModified = true;
        return std::nullopt;
    };

    for (std::size_t incomingIndex = 0U; incomingIndex < system.incomingBolides.size(); ++incomingIndex) {
        auto& bolide = system.incomingBolides[incomingIndex];
        if (bolide.impacted) {
            continue;
        }
        const double remainingSeconds =
            bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, system.currentTimestamp);
        bolide.currentWorldPositionMeters = evaluateIncomingBolideWorldPositionMeters(
            bolide, system.currentTimestamp, system.surfaceGravityMetersPerSecondSquared);
        bolide.atmosphericPressureScale = std::max(atmosphericPressureScale, 0.0);
        bolide.surfaceTemperatureKelvin = evaluateApproachHeatingTemperatureKelvin(
            remainingSeconds, bolide.forecast.impactSpeedMetersPerSecond, bolide.atmosphericPressureScale);

        if (remainingSeconds <= 0.0) {
            bolide.impacted = true;
            impactedIncomingIndices.push_back(incomingIndex);
            bolide.currentWorldPositionMeters = bolide.impactGroundWorldPositionMeters;
            if (!hasProcessedEvent(system, bolide.forecast.eventIdentifier)) {
                processedIdentifiersThisStep.push_back(bolide.forecast.eventIdentifier);
            }
            recordProcessedImpactEvent(system, bolide.forecast.eventIdentifier);
            if (system.forcedWatchEventIdentifier == bolide.forecast.eventIdentifier) {
                system.forcedWatchEventIdentifier = 0U;
            }

            const double surfaceDistanceMeters = computeSurfaceDistanceMeters(
                normalizedObserver, bolide.forecast.impactDirectionUnit, system.planetRadiusMeters);
            const auto nonBlockingOptions = makeNonBlockingHorizonSamplingOptions(surfaceDistanceMeters);
            const regionalCrustCascade::RegionalCascadeSamplingOptions* samplingOptions =
                bolide.usesAuthoritativeRelief ? nullptr : &nonBlockingOptions;
            const glm::dvec3 impactDirection{bolide.forecast.impactDirectionUnit.coordinateX,
                                             bolide.forecast.impactDirectionUnit.coordinateY,
                                             bolide.forecast.impactDirectionUnit.coordinateZ};
            const std::uint32_t hostCellIndex = resolveImpactHostCellIndex(effectiveRelief, impactDirection);
            const simulation::time::ExactSeconds exactImpactTimeSeconds =
                bolide.forecast.impactTimestamp.toExactSeconds();
            ++bolideEventSequence;

            const simulation::history::CarrierReference impactSurfaceTileCarrier =
                surfaceFlowPatch::makeSurfaceTileCarrierReference(impactDirection, system.planetRadiusMeters,
                                                                  hostCellIndex, bolide.forecast.projectileSpeciesKey);
            simulation::history::CarrierReference bolideEntryCarrier = impactSurfaceTileCarrier;
            bolideEntryCarrier.carrierKind = simulation::history::CarrierKind::BolideBody;

            // BolideEntry marks physical impact arrival at bolide.forecast.impactTimestamp with full sub-second
            // precision.
            const std::size_t bolideEntryBatchIndex = outcome.pendingHistoryEvents.entries.size();
            outcome.pendingHistoryEvents.entries.push_back(simulation::history::LocalCausalEventEntry{
                .record =
                    simulation::history::HistoryEventRecord{
                        .domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
                        .eventKind = simulation::history::HistoryEventKind::BolideEntry,
                        .position =
                            simulation::history::HistoryPosition{
                                .runIdentifier = system.sourceRunIdentity,
                                .exactTimeSeconds = exactImpactTimeSeconds,
                                .clockModeIdentifier = 1U,
                                .phaseIdentifier = 1U,
                                .substepIndex = bolideEventSequence,
                            },
                        .carrier = bolideEntryCarrier,
                        .primaryQuantity = bolide.forecast.projectileMassKilograms,
                        .secondaryQuantity = bolide.forecast.kineticEnergyJoules,
                    },
                .localCauseIndex = simulation::history::noLocalCauseEventIndex,
                .stableLocalKey = bolide.forecast.eventIdentifier,
                .mandatory = true,
            });

            std::uint32_t sampleHint = surfaceExplorer::invalidDelaunayTriangleHint;
            const auto surfaceSample = surfaceExplorer::sampleSurfaceReliefWithHint(
                effectiveRelief, impactDirection, sampleHint, nullptr, samplingOptions);
            const double ambientKelvin = surfaceSample.surfaceTemperatureKelvin > 0.0f
                                             ? static_cast<double>(surfaceSample.surfaceTemperatureKelvin)
                                             : defaultTarget.surfaceSkinTemperatureKelvin;

            const double localMobileFluidDepthMeters = effectiveRelief.localFlow
                                                           ? surfaceExplorer::sampleLocalSurfaceFlowMobileDepthMeters(
                                                                 *effectiveRelief.localFlow, impactDirection)
                                                           : 0.0;
            const bool airburstOccurred = bolide.forecast.airburstOccurred;
            const bool hitMobileLiquidSurface =
                !airburstOccurred &&
                ((localMobileFluidDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
                 !bolide.forecast.hitsSolidCrust);
            const bool brakedSubHypervelocityFall =
                !airburstOccurred && bolide.forecast.atmosphericEntryEvaluated &&
                bolide.forecast.surfaceImpactSpeedMetersPerSecond <
                    simulation::crustalImpacts::minimumCrateringSurfaceSpeedMetersPerSecond;
            const bool nonCrateringSolidFall = !airburstOccurred && !hitMobileLiquidSurface &&
                                               bolide.forecast.hitsSolidCrust &&
                                               !(bolide.forecast.predictedCrater.rimRadiusMeters > 0.0f);

            const double authoritativeSurfaceKineticEnergy =
                bolide.forecast.atmosphericEntryEvaluated
                    ? std::max(bolide.forecast.surfaceDeliveredKineticEnergyJoules, 0.0)
                    : (bolide.forecast.surfaceDeliveredKineticEnergyJoules > 0.0
                           ? bolide.forecast.surfaceDeliveredKineticEnergyJoules
                           : bolide.forecast.kineticEnergyJoules);
            LiveBolideImpactEventRecord impactRecord{
                .forecast = bolide.forecast,
                .impactGroundWorldPositionMeters = bolide.impactGroundWorldPositionMeters,
                .ambientTemperatureKelvin = ambientKelvin,
                .peakShockTemperatureKelvin = bolide.forecast.predictedPeakShockFloorTemperatureKelvin,
                .shockThermalEnergyJoules =
                    (airburstOccurred || bolide.forecast.atmosphericEntryEvaluated)
                        ? std::max(bolide.forecast.predictedShockThermalEnergyJoules, 0.0)
                        : (bolide.forecast.predictedShockThermalEnergyJoules > 0.0
                               ? bolide.forecast.predictedShockThermalEnergyJoules
                               : (0.35 * authoritativeSurfaceKineticEnergy *
                                  (0.40 +
                                   0.60 * std::clamp(std::sin(bolide.forecast.impactAngleRadians), 0.001, 1.0)))),
                .localMobileFluidDepthMeters = localMobileFluidDepthMeters,
                .targetMatteAlbedoRgb = surfaceSample.matteAlbedoRgb,
                .hitMobileLiquidSurface = hitMobileLiquidSurface,
            };

            const std::size_t impactEventRecordIndex = outcome.newlyImpactedEvents.size();
            outcome.pendingHistoryBindings.push_back(LiveBolideHistoryBinding{
                .targetKind = LiveBolideHistoryBindingTargetKind::ImpactEventRecord,
                .batchEntryIndex = bolideEntryBatchIndex,
                .targetIndex = impactEventRecordIndex,
            });

            std::optional<std::size_t> createdCraterLedgerIndex;
            std::size_t craterBatchIndex = simulation::history::noLocalCauseEventIndex;
            if (!airburstOccurred && !hitMobileLiquidSurface && bolide.forecast.hitsSolidCrust &&
                bolide.forecast.predictedCrater.rimRadiusMeters > 0.0f) {
                PersistentBolideCraterEdit craterEdit =
                    buildPersistentBolideCraterEdit(bolide.forecast, system.planetRadiusMeters, ambientKelvin,
                                                    speciesCatalog, system.surfaceGravityMetersPerSecondSquared);
                craterEdit.lastCommittedExcavationStep =
                    evaluateBolideCraterExcavationStep(craterEdit, system.currentTimestamp);
                auto& ledger = ensureMutableLedger();
                const auto appendedCraterIndex = ledger.craters.append(craterEdit);
                if (!appendedCraterIndex) {
                    return abortMandatoryWrite(appendedCraterIndex.error());
                }
                createdCraterLedgerIndex = *appendedCraterIndex;
                craterBatchIndex = outcome.pendingHistoryEvents.entries.size();
                // Unified CraterFormation quantities across Deep-Time and Day-Time:
                // primaryQuantity = rimDiameterMeters [m], secondaryQuantity = excavationDepthMeters [m].
                outcome.pendingHistoryEvents.entries.push_back(simulation::history::LocalCausalEventEntry{
                    .record =
                        simulation::history::HistoryEventRecord{
                            .domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
                            .eventKind = simulation::history::HistoryEventKind::CraterFormation,
                            .position =
                                simulation::history::HistoryPosition{
                                    .runIdentifier = system.sourceRunIdentity,
                                    .exactTimeSeconds = craterEdit.impactTimestamp.toExactSeconds(),
                                    .clockModeIdentifier = 1U,
                                    .phaseIdentifier = 2U,
                                    .substepIndex = bolideEventSequence,
                                },
                            .carrier = surfaceFlowPatch::makeSurfaceTileCarrierReference(
                                impactDirection, system.planetRadiusMeters, hostCellIndex,
                                bolide.forecast.projectileSpeciesKey),
                            .primaryQuantity = 2.0 * static_cast<double>(craterEdit.crater.rimRadiusMeters),
                            .secondaryQuantity = static_cast<double>(craterEdit.crater.excavationDepthMeters),
                            .payloadChannelIndex = static_cast<std::uint64_t>(*appendedCraterIndex),
                        },
                    .localCauseIndex = bolideEntryBatchIndex,
                    .stableLocalKey = bolide.forecast.eventIdentifier,
                    .mandatory = true,
                });
                const std::size_t newlyImpactedCraterIndex = outcome.newlyImpactedCraters.size();
                outcome.pendingHistoryBindings.push_back(LiveBolideHistoryBinding{
                    .targetKind = LiveBolideHistoryBindingTargetKind::CraterEdit,
                    .batchEntryIndex = craterBatchIndex,
                    .causeBatchEntryIndex = bolideEntryBatchIndex,
                    .targetIndex = *appendedCraterIndex,
                    .newlyImpactedCraterIndex = newlyImpactedCraterIndex,
                    .newlyImpactedEventIndex = impactEventRecordIndex,
                });
                ledger.currentTimestamp = system.currentTimestamp;
                effectiveRelief.liveBolideCraters = mutableLedger;
                ledgerGeometryModified = true;
                impactRecord.craterEdit = craterEdit;
                outcome.newlyImpactedCraters.push_back(std::move(craterEdit));
            }
            outcome.newlyImpactedEvents.push_back(std::move(impactRecord));

            if (airburstOccurred || brakedSubHypervelocityFall || nonCrateringSolidFall) {
                continue;
            }

            // Pre-target ejecta landing heights against the post-excavation crater relief (0.000000 m landing snap).
            surfaceExplorer::SurfaceRelief postExcavationRelief = effectiveRelief;
            if (effectiveRelief.liveBolideCraters) {
                auto finishedLedger = std::make_shared<LiveBolideCraterLedger>(*effectiveRelief.liveBolideCraters);
                finishedLedger->currentTimestamp =
                    advanceBolideTimestamp(system.currentTimestamp, craterExcavationMaximumDurationSeconds + 1.0);
                postExcavationRelief.liveBolideCraters = std::move(finishedLedger);
            }
            if (!prePruneEjectaBackup.has_value() &&
                system.ejectaVoxels.size() + maximumSingleImpactBallisticEjectaSpawnCount >
                    maximumActiveBallisticEjectaVoxels) {
                prePruneEjectaBackup = system.ejectaVoxels;
            }
            std::vector<ActiveBallisticEjectaVoxel> prunedEjecta;
            const BallisticEjectaSpawnResult spawnResult = spawnBallisticEjectaVoxels(
                system.planetSeed, bolide.forecast, bolide.forecast.impactTimestamp,
                bolide.impactGroundWorldPositionMeters, system.planetRadiusMeters,
                system.surfaceGravityMetersPerSecondSquared, ambientKelvin, surfaceSample.matteAlbedoRgb,
                speciesCatalog, postExcavationRelief, system.ejectaVoxels, samplingOptions, &prunedEjecta);
            for (const ActiveBallisticEjectaVoxel& prunedVoxel : prunedEjecta) {
                if (auto depositError = commitDepositedEjectaVoxel(prunedVoxel); depositError) {
                    return abortMandatoryWrite(std::move(*depositError));
                }
            }
            const std::size_t ejectaLocalCauseBatchIndex =
                craterBatchIndex != simulation::history::noLocalCauseEventIndex ? craterBatchIndex
                                                                                : bolideEntryBatchIndex;
            const std::size_t firstSpawnedIndex = spawnResult.firstSpawnedIndex;
            const std::size_t spawnedEndIndex =
                std::min(firstSpawnedIndex + spawnResult.spawnedCount, system.ejectaVoxels.size());
            for (std::size_t ejectaIndex = firstSpawnedIndex; ejectaIndex < spawnedEndIndex; ++ejectaIndex) {
                system.ejectaVoxels[ejectaIndex].pendingLocalCauseBatchIndex = ejectaLocalCauseBatchIndex;
            }

            // Conserve excavated + projectile volume strictly across analytical crater + discrete ballistic ejecta:
            //   -V_bowl + analyticalEjectaVolumeScale * V_rim + V_discreteEjecta == V_projectile (zero 30x
            //   fabrication), using exact post-pruning spawn range [firstSpawnedIndex, spawnedEndIndex) and the single
            //   authoritative physical fragment volume shared across dry & liquid landings (E1).
            if (createdCraterLedgerIndex.has_value() && mutableLedger &&
                *createdCraterLedgerIndex < mutableLedger->craters.size()) {
                double spawnedDiscreteEjectaVolumeCubicMeters = 0.0;
                for (std::size_t ejectaIndex = firstSpawnedIndex; ejectaIndex < spawnedEndIndex; ++ejectaIndex) {
                    spawnedDiscreteEjectaVolumeCubicMeters +=
                        readBallisticEjectaPhysicalVolumeCubicMeters(system.ejectaVoxels[ejectaIndex]);
                }
                auto& committedCrater = mutableLedger->craters[*createdCraterLedgerIndex];
                const double analyticalPositiveRimVolumeCubicMeters =
                    simulation::crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(
                        committedCrater.crater, committedCrater.surfaceGravityMetersPerSecondSquared);
                const double projectileVolumeCubicMeters =
                    bolide.forecast.predictedAccretedVolumeCubicMeters > 0.0
                        ? bolide.forecast.predictedAccretedVolumeCubicMeters
                        : (bolide.forecast.projectileMassKilograms /
                           std::max(bolide.forecast.projectileDensityKilogramsPerCubicMeter, 1.0));
                if (analyticalPositiveRimVolumeCubicMeters > 1.0e-6) {
                    const double maximumDiscreteEjectaVolume =
                        projectileVolumeCubicMeters + 0.85 * analyticalPositiveRimVolumeCubicMeters;
                    if (spawnedDiscreteEjectaVolumeCubicMeters > maximumDiscreteEjectaVolume &&
                        spawnedDiscreteEjectaVolumeCubicMeters > 0.0) {
                        const double heightScale = maximumDiscreteEjectaVolume / spawnedDiscreteEjectaVolumeCubicMeters;
                        double rescaledVolumeSum = 0.0;
                        for (std::size_t ejectaIndex = firstSpawnedIndex; ejectaIndex < spawnedEndIndex;
                             ++ejectaIndex) {
                            auto& spawned = system.ejectaVoxels[ejectaIndex];
                            for (float& cellAddedHeight : spawned.targetCellAddedHeightMeters) {
                                cellAddedHeight =
                                    static_cast<float>(static_cast<double>(cellAddedHeight) * heightScale);
                            }
                            spawned.physicalVolumeCubicMeters =
                                computeBallisticEjectaCellDepositedVolumeCubicMeters(spawned);
                            rescaledVolumeSum += spawned.physicalVolumeCubicMeters;
                        }
                        spawnedDiscreteEjectaVolumeCubicMeters = rescaledVolumeSum;
                    }
                    const double conservedRimScale =
                        std::max(0.15, 1.0 - (spawnedDiscreteEjectaVolumeCubicMeters - projectileVolumeCubicMeters) /
                                                 analyticalPositiveRimVolumeCubicMeters);
                    committedCrater.analyticalEjectaVolumeScale = conservedRimScale;
                    if (!outcome.newlyImpactedCraters.empty()) {
                        outcome.newlyImpactedCraters.back().analyticalEjectaVolumeScale = conservedRimScale;
                    }
                    if (!outcome.newlyImpactedEvents.empty() && outcome.newlyImpactedEvents.back().craterEdit) {
                        outcome.newlyImpactedEvents.back().craterEdit->analyticalEjectaVolumeScale = conservedRimScale;
                    }
                }
            }
        }
    }

    // Advance Maxwell (1977) quantized excavation buckets for active craters, triggering at most 6 selective updates.
    if (const LiveBolideCraterLedger* checkLedger = mutableLedger ? mutableLedger.get() : system.craterLedger.get();
        checkLedger != nullptr) {
        for (std::size_t craterIndex = 0U; craterIndex < checkLedger->craters.size(); ++craterIndex) {
            const auto& crater = checkLedger->craters[craterIndex];
            const int targetStep = evaluateBolideCraterExcavationStep(crater, system.currentTimestamp);
            if (targetStep > crater.lastCommittedExcavationStep) {
                auto& ledger = ensureMutableLedger();
                ledger.craters[craterIndex].lastCommittedExcavationStep = targetStep;
                ledgerGeometryModified = true;
            }
        }
    }

    // Closed-form ballistic flight integration: ZERO per-frame terrain queries, ZERO substep snowball,
    // ZERO rotated cubes, deferred liquid-landing conservation handoff, and exact 0.000000 m solid ledger commits!
    for (std::size_t ejectaIndex = 0U; ejectaIndex < system.ejectaVoxels.size(); ++ejectaIndex) {
        auto& ejecta = system.ejectaVoxels[ejectaIndex];
        if (ejecta.pendingLiquidAbsorption) {
            // Any unabsorbed liquid-landing ejecta left unresolved from a prior step falls back conservatively to solid
            // depositedVoxelPatches so zero ejecta packets can ever be silently dropped.
            if (auto depositError = commitDepositedEjectaVoxel(ejecta); depositError) {
                return abortMandatoryWrite(std::move(*depositError));
            }
            ejecta.pendingLiquidAbsorption = false;
            ejecta.settled = true;
            continue;
        }
        const double elapsedSinceLaunchSeconds =
            bolideTimestampDifferenceSeconds(system.currentTimestamp, ejecta.launchTimestamp);
        if (elapsedSinceLaunchSeconds < 0.0) {
            ejecta.ageSeconds = elapsedSinceLaunchSeconds;
            ejecta.worldPositionMeters = ejecta.launchWorldPositionMeters;
            ejecta.worldVelocityMetersPerSecond = ejecta.launchVelocityWorldMetersPerSecond;
            ejecta.temperatureKelvin = ejecta.initialTemperatureKelvin;
            if (ejecta.secondaryInitialTemperatureKelvin > 0.0f) {
                ejecta.secondaryTemperatureKelvin = ejecta.secondaryInitialTemperatureKelvin;
            }
            continue;
        }
        ejecta.ageSeconds = elapsedSinceLaunchSeconds;
        const double clampedFlightSeconds = std::min(ejecta.ageSeconds, ejecta.flightDurationSeconds);
        ejecta.worldPositionMeters =
            ejecta.launchWorldPositionMeters + ejecta.launchVelocityWorldMetersPerSecond * clampedFlightSeconds +
            0.5 * ejecta.gravityAccelerationWorldMetersPerSecondSquared * (clampedFlightSeconds * clampedFlightSeconds);
        ejecta.worldVelocityMetersPerSecond =
            ejecta.launchVelocityWorldMetersPerSecond +
            ejecta.gravityAccelerationWorldMetersPerSecondSquared * clampedFlightSeconds;
        ejecta.temperatureKelvin = static_cast<float>(evaluateRadiativelyCooledTemperatureKelvin(
            static_cast<double>(ejecta.initialTemperatureKelvin), static_cast<double>(ejecta.ambientTemperatureKelvin),
            ejecta.radiativeCoolingRateCoefficient, clampedFlightSeconds));
        if (ejecta.secondaryInitialTemperatureKelvin > 0.0f) {
            ejecta.secondaryTemperatureKelvin = static_cast<float>(evaluateRadiativelyCooledTemperatureKelvin(
                static_cast<double>(ejecta.secondaryInitialTemperatureKelvin),
                static_cast<double>(ejecta.ambientTemperatureKelvin), ejecta.radiativeCoolingRateCoefficient,
                clampedFlightSeconds));
        }

        if (ejecta.ageSeconds >= ejecta.flightDurationSeconds) {
            const glm::dvec3 landingDirectionUnit = glm::normalize(ejecta.targetWorldPositionMeters);
            const double landingLiquidDepthMeters = effectiveRelief.localFlow
                                                        ? surfaceExplorer::sampleLocalSurfaceFlowMobileDepthMeters(
                                                              *effectiveRelief.localFlow, landingDirectionUnit)
                                                        : 0.0;
            if (landingLiquidDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
                const double volumeCubicMeters = readBallisticEjectaPhysicalVolumeCubicMeters(ejecta);
                const double density = static_cast<double>(ejecta.densityKilogramsPerCubicMeter);
                ejecta.pendingLiquidAbsorption = true;
                outcome.landedIntoLiquidEjecta.push_back(LandedLiquidEjectaPacket{
                    .ejectaVoxelIndex = ejectaIndex,
                    .landingDirectionUnit = landingDirectionUnit,
                    .impactVelocityWorldMetersPerSecond = ejecta.worldVelocityMetersPerSecond,
                    .volumeCubicMeters = volumeCubicMeters,
                    .massKilograms = volumeCubicMeters * density,
                    .temperatureKelvin = static_cast<double>(ejecta.temperatureKelvin),
                    .specificHeatJoulesPerKilogramKelvin =
                        static_cast<double>(ejecta.specificHeatJoulesPerKilogramKelvin),
                    .densityKilogramsPerCubicMeter = density,
                    .impactSpeedMetersPerSecond = glm::length(ejecta.worldVelocityMetersPerSecond),
                });
            } else {
                if (auto depositError = commitDepositedEjectaVoxel(ejecta); depositError) {
                    return abortMandatoryWrite(std::move(*depositError));
                }
                ejecta.settled = true;
            }
        }
    }

    // When a direct CausalHistoryLedger is supplied, commit the prepared batch atomically BEFORE finalizing state so
    // any mandatory history write error rolls back with zero partial orphan events or unrecorded craters.
    if (effectiveHistoryLedger != nullptr && !outcome.pendingHistoryEvents.empty()) {
        auto committed =
            effectiveHistoryLedger->recordEventBatch(outcome.pendingHistoryEvents, system.sourceRunIdentity, 0U);
        if (!committed) {
            return abortMandatoryWrite(std::move(committed.error()));
        }
        outcome.skippedOptionalHistoryEventCount += committed->skippedOptionalEventCount;
        applyCommittedBolideHistoryBindings(mutableLedger.get(), system.ejectaVoxels, outcome, *committed);
        outcome.pendingHistoryEvents.clear();
        outcome.pendingHistoryBindings.clear();
    }
    if (openedProcessedCandidate) {
        system.processedImpactEventIdentifiers.commitCandidate();
    }

    std::erase_if(system.incomingBolides, [](const ActiveIncomingBolide& entry) noexcept {
        return entry.impacted;
    });
    // Only erase settled solid ejecta; remap pending liquid packet indices if earlier solid entries were erased.
    std::vector<std::size_t> remappedIndices(system.ejectaVoxels.size(), system.ejectaVoxels.size());
    std::size_t writeIndex = 0U;
    for (std::size_t readIndex = 0U; readIndex < system.ejectaVoxels.size(); ++readIndex) {
        if (system.ejectaVoxels[readIndex].settled) {
            continue;
        }
        remappedIndices[readIndex] = writeIndex;
        if (writeIndex != readIndex) {
            system.ejectaVoxels[writeIndex] = std::move(system.ejectaVoxels[readIndex]);
        }
        ++writeIndex;
    }
    system.ejectaVoxels.resize(writeIndex);
    for (auto& packet : outcome.landedIntoLiquidEjecta) {
        if (packet.ejectaVoxelIndex < remappedIndices.size()) {
            packet.ejectaVoxelIndex = remappedIndices[packet.ejectaVoxelIndex];
        }
    }

    if (ledgerGeometryModified) {
        auto& ledger = ensureMutableLedger();
        ++ledger.ledgerRevision;
        ledger.currentTimestamp = system.currentTimestamp;
        outcome.craterLedgerChanged = true;
    }

    const std::int64_t nextThermalBucket = computeThermalBucketIndex(system.currentTimestamp);
    const LiveBolideCraterLedger* activeLedgerPointer = mutableLedger ? mutableLedger.get() : system.craterLedger.get();
    const bool hasWarmCrater = anyLiveBolideCraterVisiblyIncandescent(activeLedgerPointer, system.currentTimestamp);
    const bool cooledBelowThresholdOnStep = wasWarmBeforeStep && !hasWarmCrater;
    if (mutableLedger || hasWarmCrater || cooledBelowThresholdOnStep) {
        auto& ledger = ensureMutableLedger();
        ledger.currentTimestamp = system.currentTimestamp;
        if ((hasWarmCrater && nextThermalBucket > previousThermalBucket) || cooledBelowThresholdOnStep) {
            ++ledger.thermalBucketRevision;
            outcome.thermalCoolingBucketChanged = true;
        }
        system.craterLedger = std::move(mutableLedger);
    }

    if (!system.incomingBolides.empty() || !system.ejectaVoxels.empty() || outcome.craterLedgerChanged ||
        outcome.thermalCoolingBucketChanged) {
        ++system.visualRevision;
    }
    return outcome;
}

void bindCommittedLiveSurfaceBolideHistoryIdentifiers(
    LiveSurfaceBolideSystem& system, LiveSurfaceBolideStepOutcome& outcome,
    const simulation::history::CommittedEventBatchResult& committedBatch) {
    if (system.craterLedger && !outcome.pendingHistoryBindings.empty()) {
        auto updatedLedger = std::make_shared<LiveBolideCraterLedger>(*system.craterLedger);
        applyCommittedBolideHistoryBindings(updatedLedger.get(), system.ejectaVoxels, outcome, committedBatch);
        system.craterLedger = std::move(updatedLedger);
    } else {
        applyCommittedBolideHistoryBindings(nullptr, system.ejectaVoxels, outcome, committedBatch);
    }
}

void resolveLandedLiquidEjectaHandoff(LiveSurfaceBolideSystem& system,
                                      std::span<const LandedLiquidEjectaPacket> landedPackets,
                                      std::span<const std::uint8_t> absorbedByFlowPatch, bool& craterLedgerChangedOut,
                                      simulation::history::CausalHistoryLedger* historyLedger,
                                      LiveSurfaceBolideStepOutcome* historyOutcomeOut) {
    craterLedgerChangedOut = false;
    if (landedPackets.empty() || system.ejectaVoxels.empty()) {
        return;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;
    std::shared_ptr<LiveBolideCraterLedger> mutableLedger;
    const auto ensureMutableLedger = [&]() -> LiveBolideCraterLedger& {
        if (!mutableLedger) {
            mutableLedger = system.craterLedger ? std::make_shared<LiveBolideCraterLedger>(*system.craterLedger)
                                                : std::make_shared<LiveBolideCraterLedger>();
        }
        return *mutableLedger;
    };

    LiveSurfaceBolideStepOutcome localOutcome{};
    LiveSurfaceBolideStepOutcome& targetOutcome = historyOutcomeOut != nullptr ? *historyOutcomeOut : localOutcome;
    std::uint32_t depositionSequence = 0U;

    for (std::size_t packetIndex = 0U; packetIndex < landedPackets.size(); ++packetIndex) {
        const std::size_t ejectaIndex = landedPackets[packetIndex].ejectaVoxelIndex;
        if (ejectaIndex >= system.ejectaVoxels.size()) {
            continue;
        }
        auto& ejecta = system.ejectaVoxels[ejectaIndex];
        if (!ejecta.pendingLiquidAbsorption) {
            continue;
        }
        const bool wasAbsorbed = packetIndex < absorbedByFlowPatch.size() && absorbedByFlowPatch[packetIndex] != 0U;
        if (!wasAbsorbed) {
            auto& ledger = ensureMutableLedger();
            const auto deposited = commitLandedVoxelIntoDepositedPatchChannelWithBatch(
                ledger.depositedVoxelPatches, ejecta, system.planetRadiusMeters, &targetOutcome.pendingHistoryEvents,
                system.sourceRunIdentity, simulation::history::HistoryDomainKind::SurfaceBolides,
                simulation::history::HistoryEventKind::EjectaDeposition, ++depositionSequence);
            if (!deposited) {
                targetOutcome.mandatoryWriteFailed = true;
                targetOutcome.historyCommitError = deposited.error();
                targetOutcome.pendingHistoryEvents.clear();
                targetOutcome.pendingHistoryBindings.clear();
                return;
            }
            if (deposited->emittedHistoryEvent) {
                targetOutcome.pendingHistoryBindings.push_back(LiveBolideHistoryBinding{
                    .targetKind = LiveBolideHistoryBindingTargetKind::DepositedPatch,
                    .batchEntryIndex = deposited->historyBatchIndex,
                    .causeBatchEntryIndex = ejecta.pendingLocalCauseBatchIndex,
                    .targetIndex = deposited->patchIndex,
                });
            }
            craterLedgerChangedOut = true;
        }
        ejecta.pendingLiquidAbsorption = false;
        ejecta.settled = true;
    }

    if (effectiveHistoryLedger != nullptr && !targetOutcome.pendingHistoryEvents.empty()) {
        auto committed =
            effectiveHistoryLedger->recordEventBatch(targetOutcome.pendingHistoryEvents, system.sourceRunIdentity, 0U);
        if (!committed) {
            targetOutcome.mandatoryWriteFailed = true;
            targetOutcome.historyCommitError = std::move(committed.error());
            targetOutcome.pendingHistoryEvents.clear();
            targetOutcome.pendingHistoryBindings.clear();
            craterLedgerChangedOut = false;
            return;
        }
        targetOutcome.skippedOptionalHistoryEventCount += committed->skippedOptionalEventCount;
        applyCommittedBolideHistoryBindings(mutableLedger.get(), system.ejectaVoxels, targetOutcome, *committed);
        targetOutcome.pendingHistoryEvents.clear();
        targetOutcome.pendingHistoryBindings.clear();
    }

    std::erase_if(system.ejectaVoxels, [](const ActiveBallisticEjectaVoxel& entry) noexcept {
        return entry.settled;
    });
    if (mutableLedger) {
        ++mutableLedger->ledgerRevision;
        mutableLedger->currentTimestamp = system.currentTimestamp;
        system.craterLedger = std::move(mutableLedger);
        ++system.visualRevision;
    }
}

std::optional<ActiveInboundBolideWarning> findNearbyInboundBolideWarning(
    const LiveSurfaceBolideSystem& system, const glm::dvec3& observerDirectionUnit) noexcept {
    std::optional<ActiveInboundBolideWarning> nearest;
    for (const auto& bolide : system.incomingBolides) {
        if (bolide.impacted) {
            continue;
        }
        const double remainingSeconds =
            bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, system.currentTimestamp);
        if (remainingSeconds <= 0.0 || remainingSeconds > localBolideHudWarningSeconds) {
            continue;
        }
        const double surfaceDistanceMeters = computeSurfaceDistanceMeters(
            observerDirectionUnit, bolide.forecast.impactDirectionUnit, system.planetRadiusMeters);
        if (surfaceDistanceMeters > localBolideHudWarningRangeMeters) {
            continue;
        }
        if (!nearest || remainingSeconds < nearest->remainingSeconds) {
            nearest = ActiveInboundBolideWarning{
                .forecast = bolide.forecast,
                .remainingSeconds = remainingSeconds,
                .surfaceDistanceMeters = surfaceDistanceMeters,
            };
        }
    }
    return nearest;
}

} // namespace derivean::engine::surfaceBolides
