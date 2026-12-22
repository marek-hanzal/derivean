#include "planet/fn/BolideTargetSampling.hpp"
#include "planet/fn/CoupleSeismicSurfaceFlow.hpp"
#include "planet/fn/SampleSurfaceExplorerSkinTemperature.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <optional>
#include <thread>

namespace derivean::application {
namespace {

using namespace engine::surfaceBolides;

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

PlanetControl::Result PlanetControl::watchUpcomingBolideImpact(const UpcomingBolideForecast& forecast) {
    auto status = read();
    if (!status.snapshot || status.snapshot->columns() == nullptr) {
        return std::unexpected("No planet available.");
    }

    const auto waitUntilIdle = [&](std::chrono::milliseconds timeout) -> engine::planetRun::Status {
        const auto deadline = std::chrono::steady_clock::now() + timeout;
        auto current = read();
        while (current.phase == engine::planetRun::Phase::running && std::chrono::steady_clock::now() < deadline) {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
            current = read();
        }
        return current;
    };

    if (status.phase == engine::planetRun::Phase::running) {
        static_cast<void>(pause());
        status = waitUntilIdle(std::chrono::milliseconds(3000));
        if (status.phase == engine::planetRun::Phase::running) {
            return std::unexpected("Could not pause planet calculation before watching impact.");
        }
    }

    if (status.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime) {
        if (auto entered = enterDayTime(); !entered) {
            return entered;
        }
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(3000);
        do {
            status = read();
            if (status.snapshot && status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime &&
                status.phase != engine::planetRun::Phase::running) {
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        } while (std::chrono::steady_clock::now() < deadline);
        if (!status.snapshot || status.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime) {
            return std::unexpected("Timed out entering Day Time for bolide watch.");
        }
    }

    auto& surface = surfaceSession_.surface;
    const ExactBolideTimestamp snapshotTimestamp =
        makeBolideTimestampFromExactSeconds(status.snapshot->sample->time.elapsedSeconds);
    const ExactBolideTimestamp currentEffectiveTimestamp =
        surface.active ? advanceBolideTimestamp(snapshotTimestamp, surface.localElapsedSeconds) : snapshotTimestamp;
    const double leadTimeSeconds =
        bolideTimestampDifferenceSeconds(forecast.impactTimestamp, currentEffectiveTimestamp);
    if (leadTimeSeconds <= 0.25) {
        liveHazards_.cachedUpcomingBolide.reset();
        return std::unexpected("This bolide has already impacted.");
    }

    double targetSubSecondRemainder = surface.active ? surface.localElapsedSeconds : 0.0;
    if (leadTimeSeconds > localBolideWatchLeadTimeSeconds) {
        const ExactBolideTimestamp targetTimestamp =
            advanceBolideTimestamp(forecast.impactTimestamp, -localBolideWatchLeadTimeSeconds);
        const double jumpFromSnapshotSeconds = bolideTimestampDifferenceSeconds(targetTimestamp, snapshotTimestamp);
        const auto wholeJumpSeconds = static_cast<std::int64_t>(std::floor(jumpFromSnapshotSeconds));
        targetSubSecondRemainder =
            std::clamp(jumpFromSnapshotSeconds - static_cast<double>(wholeJumpSeconds), 0.0, 0.999999);
        if (wholeJumpSeconds >= 1) {
            const std::uint64_t previousRevision = status.snapshot->revision();
            if (auto jumped = advanceDayTime(simulation::time::ExactSeconds{wholeJumpSeconds}); !jumped) {
                return jumped;
            }
            const auto deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(12000);
            do {
                status = read();
                if (status.phase == engine::planetRun::Phase::failed) {
                    return std::unexpected(status.error.empty() ? "Failed advancing Day Time to bolide approach."
                                                                : status.error);
                }
                if (status.phase != engine::planetRun::Phase::running && status.snapshot &&
                    status.snapshot->revision() != previousRevision) {
                    break;
                }
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
            } while (std::chrono::steady_clock::now() < deadline);
            if (!status.snapshot || status.phase == engine::planetRun::Phase::running) {
                return std::unexpected("Timed out advancing Day Time to T-30s.");
            }
        }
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

    status = read();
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
        refreshSurfaceGroundReadings(surface, status.snapshot->reference.meanSurfaceRadiusMeters);
    }
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    presentation_.prepared.reset();
    return {};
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
