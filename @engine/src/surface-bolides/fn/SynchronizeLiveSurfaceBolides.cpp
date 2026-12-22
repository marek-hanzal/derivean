#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/InternalLiveSurfaceBolideHelpers.hpp"

#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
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
        const double surfaceDistanceMeters = detail::computeSurfaceDistanceMeters(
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
