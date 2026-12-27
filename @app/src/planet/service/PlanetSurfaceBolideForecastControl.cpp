#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-session/fn/BeginSurfaceTimeTransition.hpp"
#include "surface-session/fn/BolideTargetSampling.hpp"
#include "surface-session/fn/CoupleSurfaceHazards.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>

namespace derivean::application {
namespace {

using namespace engine::surfaceBolides;
using namespace engine::surfaceSession;

} // namespace

ExactBolideTimestamp PlanetControl::computeEffectiveBolideTimestamp(
    const engine::planetRun::Snapshot& snapshot) const noexcept {
    const auto& surface = surfaceSession_.surface;
    const double localOffsetSeconds =
        (surface.active && std::isfinite(surface.localElapsedSeconds) && surface.localElapsedSeconds > 0.0)
            ? surface.localElapsedSeconds
            : 0.0;
    return makeBolideTimestampFromExactSeconds(snapshot.sample->time.elapsedSeconds, localOffsetSeconds);
}

void PlanetControl::refreshUpcomingBolideForecast(const engine::planetRun::Snapshot& snapshot,
                                                  std::uint64_t configurationSeed) {
    if (snapshot.columns() == nullptr) {
        liveHazards_.cachedUpcomingBolide.reset();
        return;
    }
    const std::uint64_t matterRevision = snapshot.revision();
    const ExactBolideTimestamp currentTimestamp = computeEffectiveBolideTimestamp(snapshot);
    const bool trackingWatchedImpact =
        liveHazards_.cachedUpcomingBolide.has_value() && liveHazards_.liveBolideSystem != nullptr &&
        liveHazards_.liveBolideSystem->forcedWatchEventIdentifier != 0U &&
        liveHazards_.liveBolideSystem->forcedWatchEventIdentifier == liveHazards_.cachedUpcomingBolide->eventIdentifier;
    const double minimumRetainedLeadSeconds = trackingWatchedImpact ? 0.0 : localBolideMinimumMapForecastLeadSeconds;
    if (liveHazards_.cachedBolideForecastRunIdentity == snapshot.runIdentity &&
        liveHazards_.cachedBolideForecastMatterRevision == matterRevision &&
        liveHazards_.cachedUpcomingBolide.has_value() &&
        currentTimestamp >= liveHazards_.cachedBolideForecastTimestamp &&
        bolideTimestampDifferenceSeconds(liveHazards_.cachedUpcomingBolide->impactTimestamp, currentTimestamp) >
            minimumRetainedLeadSeconds) {
        return;
    }

    const std::uint64_t planetSeed = snapshot.planetSeed != 0U ? snapshot.planetSeed : configurationSeed;
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double gravityMetersPerSecondSquared = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double escapeVelocityMetersPerSecond =
        computePlanetEscapeVelocityMetersPerSecond(gravityMetersPerSecondSquared, radiusMeters);

    // Guarantee >= 30 s map warning and watch lead time even at Hadean Step 5 where global impacts arrive every ~6.5 s.
    BolideForecastQuery query{};
    query.planetSeed = planetSeed;
    query.startTimestamp = advanceBolideTimestamp(currentTimestamp, localBolideWatchLeadTimeSeconds);
    query.lookaheadDurationSeconds = localBolideDefaultForecastHorizonSeconds;
    query.maximumForecastCount = 1U;
    query.planetRadiusMeters = radiusMeters;
    query.surfaceGravityMetersPerSecondSquared = gravityMetersPerSecondSquared;
    query.escapeVelocityMetersPerSecond = escapeVelocityMetersPerSecond;
    query.speciesCatalog = sharedBolideSpeciesCatalog();
    query.sampleTargetAtDirection = [&](const core::Vector3Double& directionUnit) {
        return sampleSnapshotImpactTargetProperties(snapshot, gravityMetersPerSecondSquared,
                                                    escapeVelocityMetersPerSecond, directionUnit);
    };

    const auto forecasts = forecastUpcomingBolideImpacts(query);
    liveHazards_.cachedBolideForecastRunIdentity = snapshot.runIdentity;
    liveHazards_.cachedBolideForecastMatterRevision = matterRevision;
    liveHazards_.cachedBolideForecastTimestamp = currentTimestamp;
    liveHazards_.cachedUpcomingBolide =
        forecasts.empty() ? std::nullopt : std::optional<UpcomingBolideForecast>{forecasts.front()};
}

PlanetControl::Result PlanetControl::finalizePendingWatchBolide(const UpcomingBolideForecast& forecast,
                                                                double targetSubSecondRemainder) {
    auto& surface = surfaceSession_.surface;
    const auto preLandingStatus = read();
    if (preLandingStatus.snapshot && preLandingStatus.snapshot->columns() != nullptr && surfaceFlow_.store) {
        static_cast<void>(engine::surfaceFlowPatch::synchronizePersistentSurfaceFlowStoreForSnapshot(
            *surfaceFlow_.store, *preLandingStatus.snapshot, targetSubSecondRemainder));
    }

    Result landingResult{};
    if (!surface.active) {
        if (surfaceFlow_.store) {
            surfaceFlow_.store->sessionElapsedSeconds = targetSubSecondRemainder;
        }
        landingResult =
            enterLocalSurface(forecast.safeLookoutDirectionUnit, false, 0.0, forecast.recommendedLookoutYawRadians,
                              forecast.recommendedLookoutPitchRadians);
    } else {
        landingResult = teleportSurface(forecast.safeLookoutDirectionUnit);
        if (landingResult) {
            landingResult = setSurfaceFlying(false);
        }
        if (landingResult) {
            landingResult =
                setSurfaceOrientation(forecast.recommendedLookoutYawRadians, forecast.recommendedLookoutPitchRadians);
        }
    }
    if (!landingResult) {
        return landingResult;
    }

    surface.liveTimePlaying = true;
    surface.localElapsedSeconds = targetSubSecondRemainder;
    if (surfaceFlow_.store) {
        surfaceFlow_.store->sessionElapsedSeconds = targetSubSecondRemainder;
    }

    const auto status = read();
    if (status.snapshot && surface.relief) {
        synchronizeLiveBolideState(*status.snapshot);
        if (liveHazards_.liveBolideSystem) {
            liveHazards_.liveBolideSystem->forcedWatchEventIdentifier = forecast.eventIdentifier;
            const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(*status.snapshot);
            activateIncomingBolideForForecast(*liveHazards_.liveBolideSystem, forecast, *surface.relief,
                                              atmosphericPressureScale);
        }
        refreshUpcomingBolideForecast(*status.snapshot, status.configuration.seed);
        refreshSurfaceDynamicBolidePresentation(*status.snapshot);
        applySurfaceExplorerGroundReadings(surface, status.snapshot->reference.meanSurfaceRadiusMeters);
    }
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    presentation_.prepared.reset();
    return {};
}

PlanetControl::Result PlanetControl::requestWatchUpcomingBolideImpact(const UpcomingBolideForecast& forecast) {
    surfaceSession_.pendingTimeTransitionError.reset();
    auto started =
        beginWatchBolideTransition(surfaceSession_.pendingTimeTransition, run_, forecast,
                                   surfaceSession_.surface.active, surfaceSession_.surface.localElapsedSeconds);
    if (!started) {
        if (started.error() == "This bolide has already impacted.") {
            liveHazards_.cachedUpcomingBolide.reset();
        }
        return std::unexpected(std::move(started.error()));
    }
    if (started->readyToFinalize) {
        static_cast<void>(pollPendingSurfaceTimeTransition());
        if (auto error = takePendingSurfaceTimeTransitionError(); error) {
            return std::unexpected(std::move(*error));
        }
    }
    return {};
}

PlanetControl::Result PlanetControl::watchUpcomingBolideImpact(const UpcomingBolideForecast& forecast) {
    if (auto started = requestWatchUpcomingBolideImpact(forecast); !started) {
        return started;
    }
    return waitForPendingSurfaceTimeTransition();
}

PlanetControl::Result PlanetControl::watchNextUpcomingBolide() {
    const auto status = read();
    if (!status.snapshot || status.snapshot->columns() == nullptr) {
        return std::unexpected("No planet available.");
    }
    refreshUpcomingBolideForecast(*status.snapshot, status.configuration.seed);
    if (!liveHazards_.cachedUpcomingBolide) {
        return std::unexpected("No upcoming bolide impact within the forecast search window.");
    }
    return watchUpcomingBolideImpact(*liveHazards_.cachedUpcomingBolide);
}

} // namespace derivean::application
