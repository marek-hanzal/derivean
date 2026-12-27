#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/InternalLiveSurfaceBolideHelpers.hpp"

#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "live-surface-time/constant/LiveSurfaceTimeConstants.hpp"
#include "live-surface-time/fn/GeologicalEpochTransition.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceBolides {

namespace detail {

void activateForecastedBolidesInHorizon(
    LiveSurfaceBolideSystem& system, const ExactBolideTimestamp& targetTimestamp, double totalDeltaSeconds,
    const surfaceExplorer::SurfaceRelief& relief,
    const simulation::crustalImpacts::LocalImpactTargetProperties& defaultTarget,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog, const glm::dvec3& normalizedObserver,
    double atmosphericPressureScale, std::uint64_t effectiveWatchIdentifier,
    const std::function<simulation::crustalImpacts::LocalImpactTargetProperties(const core::Vector3Double&)>&
        sampleTargetAtDirection) {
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
}

} // namespace detail

void synchronizeLiveSurfaceBolideSystem(
    LiveSurfaceBolideSystem& system, std::uint64_t runIdentity, std::uint64_t matterRevision, std::uint64_t planetSeed,
    double planetRadiusMeters, double surfaceGravityMetersPerSecondSquared, double escapeVelocityMetersPerSecond,
    const ExactBolideTimestamp& currentTimestamp, const ExactBolideTimestamp& committedBombardmentTimestamp,
    simulation::time::TimeMode currentTimeMode, LiveSurfaceBolideStepOutcome* settledOutcomeOut,
    bool allowTransientAirborneSettlement) {
    const ExactBolideTimestamp safeTimestamp =
        currentTimestamp.wholeSeconds < 0 ? ExactBolideTimestamp{0, 0.0} : currentTimestamp;
    const bool sameRun = system.initialized && system.sourceRunIdentity == runIdentity;
    const bool matterRevisionChanged = !system.initialized || system.sourceMatterRevision != matterRevision;
    const double deltaFromCurrent =
        system.initialized ? bolideTimestampDifferenceSeconds(safeTimestamp, system.currentTimestamp) : 0.0;
    const bool geologicalEpochJump = liveSurfaceTime::isGeologicalEpochJump(
        sameRun, system.initialized, system.currentTimestamp, safeTimestamp, currentTimeMode, matterRevisionChanged);
    const bool transientClockJumped = sameRun && !geologicalEpochJump &&
                                      deltaFromCurrent > liveSurfaceTime::liveSurfaceTransientClockJumpThresholdSeconds;

    system.planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    system.surfaceGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    system.escapeVelocityMetersPerSecond = std::max(escapeVelocityMetersPerSecond, 100.0);

    if (!sameRun) {
        system.sourceRunIdentity = runIdentity;
        system.sourceMatterRevision = matterRevision;
        system.planetSeed = planetSeed;
        system.currentTimestamp = safeTimestamp;
        system.lastTimeMode = currentTimeMode;
        system.forcedWatchEventIdentifier = 0U;
        system.incomingBolides.clear();
        system.ejectaVoxels.clear();
        system.processedImpactEventIdentifiers.clear();
        system.processedImpactEventIdentifierIndex.clear();
        system.craterLedger.reset();
        system.initialized = true;
        ++system.visualRevision;
        return;
    }

    system.sourceMatterRevision = matterRevision;
    system.planetSeed = planetSeed;
    system.lastTimeMode = currentTimeMode;

    const auto reconcileCraterLedger = [&](bool retireNonMacroLocalEntries) {
        if (!system.craterLedger || !hasActiveLiveBolideCraters(system.craterLedger.get())) {
            return;
        }
        const auto reconciled = reconcileLiveBolideCraterLedgerWithCommittedBombardment(
            system.craterLedger, committedBombardmentTimestamp, retireNonMacroLocalEntries);
        if (reconciled) {
            auto updatedLedger = std::make_shared<LiveBolideCraterLedger>(*reconciled);
            updatedLedger->currentTimestamp = system.currentTimestamp;
            system.craterLedger = std::move(updatedLedger);
        } else {
            system.craterLedger.reset();
        }
    };

    if (geologicalEpochJump) {
        system.currentTimestamp = safeTimestamp;
        system.forcedWatchEventIdentifier = 0U;
        system.incomingBolides.clear();
        system.ejectaVoxels.clear();
        system.processedImpactEventIdentifiers.clear();
        system.processedImpactEventIdentifierIndex.clear();
        reconcileCraterLedger(true);
        ++system.visualRevision;
        return;
    }

    if (transientClockJumped) {
        if (!allowTransientAirborneSettlement && !system.ejectaVoxels.empty()) {
            // Defer transient airborne ejecta settlement while a planetary boundary candidate blocks mandatory
            // history commits so airborne fragments settle cleanly with full causal history once idle.
            reconcileCraterLedger(false);
            ++system.visualRevision;
            return;
        }
        system.currentTimestamp = safeTimestamp;
        system.forcedWatchEventIdentifier = 0U;
        system.incomingBolides.clear();
        detail::settleAirborneBolideEjectaIntoLedger(system, safeTimestamp, settledOutcomeOut);
        if (settledOutcomeOut == nullptr || !settledOutcomeOut->mandatoryWriteFailed) {
            system.ejectaVoxels.clear();
        }
        reconcileCraterLedger(false);
        ++system.visualRevision;
        return;
    }

    if (matterRevisionChanged) {
        // Small Day-Time revision advance: preserve in-flight bolides and ballistic ejecta trajectories intact while
        // reconciling any macro craters already committed into PlanetColumns::impactCraters.
        if (deltaFromCurrent > 0.0) {
            system.currentTimestamp = safeTimestamp;
        }
        reconcileCraterLedger(false);
        ++system.visualRevision;
    }
}

void activateIncomingBolideForForecast(LiveSurfaceBolideSystem& system, const UpcomingBolideForecast& forecast,
                                       const surfaceExplorer::SurfaceRelief& relief, double atmosphericPressureScale,
                                       bool allowNonBlockingReliefFallback) {
    if (detail::hasProcessedEvent(system, forecast.eventIdentifier) ||
        detail::hasActiveIncomingEvent(system, forecast.eventIdentifier)) {
        return;
    }
    const glm::dvec3 normalUnit =
        glm::normalize(glm::dvec3{forecast.impactDirectionUnit.coordinateX, forecast.impactDirectionUnit.coordinateY,
                                  forecast.impactDirectionUnit.coordinateZ});
    const auto nonBlockingOptions = detail::makeNonBlockingHorizonSamplingOptions(activeBolideSimulationRangeMeters);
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
    simulation::crustalImpacts::computeImpactDownrangeAxes(forecast.impactDirectionUnit, forecast.impactAzimuthRadians,
                                                           downrangeCore, crossrangeCore);
    const glm::dvec3 downrangeUnit{downrangeCore.coordinateX, downrangeCore.coordinateY, downrangeCore.coordinateZ};
    const glm::dvec3 velocityDirection = glm::normalize(downrangeUnit * std::cos(forecast.impactAngleRadians) -
                                                        normalUnit * std::sin(forecast.impactAngleRadians));

    const auto chartAnchor = resolvePlanetFixedVoxelGridAnchor(normalUnit, system.planetRadiusMeters);
    const glm::quat gridWorldOrientation =
        computeVoxelGridWorldOrientation(chartAnchor.east, chartAnchor.up, chartAnchor.south);
    const double leadTimeSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(forecast.impactTimestamp, system.currentTimestamp));
    const double clampedAtmosphericPressureScale = std::max(atmosphericPressureScale, 0.0);
    const double resolvedScaleHeightMeters =
        detail::resolveSafeAtmosphericScaleHeightMeters(forecast.atmosphericScaleHeightMeters);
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
        .surfaceTemperatureKelvin = detail::bolideSpaceEquilibriumTemperatureKelvin,
        .atmosphericPressureScale = clampedAtmosphericPressureScale,
        .atmosphericScaleHeightMeters = resolvedScaleHeightMeters,
        .voxelMatteAlbedoRgb = meteoriteProfile.matteAlbedoRgb,
        .clusterVoxels =
            buildBolideClusterVoxels(system.planetSeed ^ forecast.eventIdentifier, forecast.projectileDiameterMeters),
        .usesAuthoritativeRelief = !allowNonBlockingReliefFallback,
        .impacted = false,
    };
    entry.currentWorldPositionMeters = evaluateIncomingBolideWorldPositionMeters(
        entry, system.currentTimestamp, system.surfaceGravityMetersPerSecondSquared);
    const double altitudeAboveGroundMeters = std::max(
        0.0, glm::length(entry.currentWorldPositionMeters) - (system.planetRadiusMeters + entry.groundElevationMeters));
    const double instantaneousSpeedMetersPerSecond = detail::evaluateIncomingBolideInstantaneousSpeedMetersPerSecond(
        entry, leadTimeSeconds, system.surfaceGravityMetersPerSecondSquared);
    entry.surfaceTemperatureKelvin = detail::evaluateApproachHeatingTemperatureKelvin(
        altitudeAboveGroundMeters, instantaneousSpeedMetersPerSecond, entry.atmosphericPressureScale,
        entry.atmosphericScaleHeightMeters, system.surfaceGravityMetersPerSecondSquared,
        static_cast<double>(meteoriteProfile.radiativeEmissivity));
    system.incomingBolides.push_back(std::move(entry));
    ++system.visualRevision;
}

} // namespace derivean::engine::surfaceBolides
