// Cohesive PlanetControl live bolide controller (~392 lines): owns deterministic upcoming bolide forecast caching,
// observer-horizon-gated 3D bolide/ejecta stepping, crater ledger synchronization, and T-30s Watch Impact landing.
#include "planet/service/PlanetControl.hpp"

#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "planet/fn/CoupleSeismicSurfaceFlow.hpp"
#include "planet/fn/SampleSurfaceExplorerSkinTemperature.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/InjectBolideImpactHeat.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <thread>
#include <utility>

namespace derivean::application {
namespace {

using namespace engine::surfaceBolides;
using namespace engine::surfaceExplorer;

[[nodiscard]] const simulation::crustalImpacts::BolideSpeciesCatalog& sharedBolideSpeciesCatalog() {
    static const auto catalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    return catalog;
}

[[nodiscard]] double computePlanetEscapeVelocityMetersPerSecond(double surfaceGravityMetersPerSecondSquared,
                                                                double planetRadiusMeters) noexcept {
    return std::sqrt(std::max(1.0, 2.0 * surfaceGravityMetersPerSecondSquared * std::max(planetRadiusMeters, 1.0)));
}

[[nodiscard]] simulation::crustalImpacts::LocalImpactTargetProperties sampleSnapshotImpactTargetProperties(
    const engine::planetRun::Snapshot& snapshot, double surfaceGravityMetersPerSecondSquared,
    double escapeVelocityMetersPerSecond, const core::Vector3Double& directionUnit) noexcept {
    if (const auto* columns = snapshot.columns();
        columns != nullptr && columns->grid != nullptr && columns->columnCount() > 0U) {
        const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*columns->grid, directionUnit);
        return simulation::columnImpacts::sampleColumnImpactTargetProperties(*columns, columnIndex,
                                                                             escapeVelocityMetersPerSecond);
    }
    simulation::crustalImpacts::LocalImpactTargetProperties properties{};
    properties.planetRadiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    properties.surfaceGravityMetersPerSecondSquared = surfaceGravityMetersPerSecondSquared;
    properties.escapeVelocityMetersPerSecond = escapeVelocityMetersPerSecond;
    return properties;
}

} // namespace

ExactBolideTimestamp PlanetControl::computeEffectiveBolideTimestamp(
    const engine::planetRun::Snapshot& snapshot) const noexcept {
    const double localOffsetSeconds =
        (surface_.active && std::isfinite(surface_.localElapsedSeconds) && surface_.localElapsedSeconds > 0.0)
            ? surface_.localElapsedSeconds
            : 0.0;
    return makeBolideTimestampFromExactSeconds(snapshot.sample->time.elapsedSeconds, localOffsetSeconds);
}

void PlanetControl::refreshUpcomingBolideForecast(const engine::planetRun::Snapshot& snapshot,
                                                  std::uint64_t configurationSeed) {
    if (snapshot.columns() == nullptr) {
        cachedUpcomingBolide_.reset();
        return;
    }
    const std::uint64_t matterRevision = snapshot.revision();
    const ExactBolideTimestamp currentTimestamp = computeEffectiveBolideTimestamp(snapshot);
    const bool trackingWatchedImpact =
        cachedUpcomingBolide_.has_value() && liveBolideSystem_ != nullptr &&
        liveBolideSystem_->forcedWatchEventIdentifier != 0U &&
        liveBolideSystem_->forcedWatchEventIdentifier == cachedUpcomingBolide_->eventIdentifier;
    const double minimumRetainedLeadSeconds = trackingWatchedImpact ? 0.0 : localBolideMinimumMapForecastLeadSeconds;
    if (cachedBolideForecastRunIdentity_ == snapshot.runIdentity &&
        cachedBolideForecastMatterRevision_ == matterRevision && cachedUpcomingBolide_.has_value() &&
        currentTimestamp >= cachedBolideForecastTimestamp_ &&
        bolideTimestampDifferenceSeconds(cachedUpcomingBolide_->impactTimestamp, currentTimestamp) >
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
    cachedBolideForecastRunIdentity_ = snapshot.runIdentity;
    cachedBolideForecastMatterRevision_ = matterRevision;
    cachedBolideForecastTimestamp_ = currentTimestamp;
    cachedUpcomingBolide_ = forecasts.empty() ? std::nullopt : std::optional<UpcomingBolideForecast>{forecasts.front()};
}

void PlanetControl::synchronizeLiveBolideState(const engine::planetRun::Snapshot& snapshot) {
    if (!surface_.active || snapshot.columns() == nullptr) {
        return;
    }
    if (!liveBolideSystem_) {
        liveBolideSystem_ = std::make_unique<LiveSurfaceBolideSystem>();
    }
    const auto status = read();
    const std::uint64_t planetSeed = snapshot.planetSeed != 0U ? snapshot.planetSeed : status.configuration.seed;
    const std::uint64_t matterRevision = snapshot.revision();
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double gravityMetersPerSecondSquared = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double escapeVelocityMetersPerSecond =
        computePlanetEscapeVelocityMetersPerSecond(gravityMetersPerSecondSquared, radiusMeters);
    const ExactBolideTimestamp currentTimestamp = computeEffectiveBolideTimestamp(snapshot);

    synchronizeLiveSurfaceBolideSystem(
        *liveBolideSystem_, snapshot.runIdentity, matterRevision, planetSeed, radiusMeters,
        gravityMetersPerSecondSquared, escapeVelocityMetersPerSecond, currentTimestamp,
        ExactBolideTimestamp{snapshot.columns()->impactCraters.elapsedBombardmentWholeSeconds,
                             snapshot.columns()->impactCraters.elapsedBombardmentFractionalSeconds});
    if (surface_.relief) {
        surface_.relief = attachLiveBolideCraterLedger(surface_.relief, liveBolideSystem_->craterLedger);
    }
    refreshSurfaceDynamicBolidePresentation(snapshot);
}

PlanetControl::Result PlanetControl::advanceLiveBolideStateForStep(const engine::planetRun::Snapshot& snapshot,
                                                                   double deltaSeconds, bool& craterExcavatedOut) {
    craterExcavatedOut = false;
    if (!surface_.active || !surface_.relief || !(deltaSeconds > 0.0)) {
        return {};
    }
    if (!liveBolideSystem_) {
        synchronizeLiveBolideState(snapshot);
    }
    const ExactBolideTimestamp targetTimestamp = computeEffectiveBolideTimestamp(snapshot);
    const double atmosphericPressureScale =
        cachedSurfaceMap_ ? cachedSurfaceMap_->surfaceAtmosphericPressureScale : 0.0;
    const glm::dvec3 observerDirectionUnit =
        surfaceGroundDirection(surface_.explorer, snapshot.reference.meanSurfaceRadiusMeters);
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double gravityMetersPerSecondSquared = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double escapeVelocityMetersPerSecond =
        computePlanetEscapeVelocityMetersPerSecond(gravityMetersPerSecondSquared, radiusMeters);
    const auto sampleTargetAtDirection = [&](const core::Vector3Double& directionUnit) {
        return sampleSnapshotImpactTargetProperties(snapshot, gravityMetersPerSecondSquared,
                                                    escapeVelocityMetersPerSecond, directionUnit);
    };
    const core::Vector3Double observerUnit{observerDirectionUnit.x, observerDirectionUnit.y, observerDirectionUnit.z};
    auto outcome = advanceLiveSurfaceBolideSystem(
        *liveBolideSystem_, targetTimestamp, *surface_.relief, sampleTargetAtDirection(observerUnit),
        sharedBolideSpeciesCatalog(), observerDirectionUnit, atmosphericPressureScale,
        liveBolideSystem_->forcedWatchEventIdentifier, nullptr, sampleTargetAtDirection);
    if (auto committed = commitLiveSurfaceBolideHistoryBatch(run_, *liveBolideSystem_, outcome); !committed) {
        return std::unexpected(std::move(committed.error()));
    }

    if (outcome.craterLedgerChanged || outcome.thermalCoolingBucketChanged) {
        const auto previousRelief = surface_.relief;
        surface_.relief = attachLiveBolideCraterLedger(surface_.relief, liveBolideSystem_->craterLedger);
        if (outcome.craterLedgerChanged) {
            craterExcavatedOut = true;
            if (!surface_.explorer.flying && previousRelief && surface_.relief) {
                reconcileSurfaceSupport(surface_.explorer, snapshot.reference.meanSurfaceRadiusMeters, *previousRelief,
                                        *surface_.relief);
            }
            if (surfaceFlowStore_) {
                if (auto* activePatch = engine::surfaceFlowPatch::activePersistentSurfaceFlowTile(*surfaceFlowStore_);
                    activePatch != nullptr && activePatch->hasActiveMobileFlow) {
                    bool heatedAnyCell = false;
                    for (const auto& newCrater : outcome.newlyImpactedCraters) {
                        heatedAnyCell |= engine::surfaceFlowPatch::injectBolideImpactHeatIntoSurfaceFlowPatch(
                            *activePatch, newCrater);
                    }
                    if (heatedAnyCell) {
                        activePatch->snapshot = engine::surfaceFlowPatch::publishLocalSurfaceFlowSnapshot(*activePatch);
                        surface_.relief = attachLocalSurfaceFlowSnapshot(surface_.relief, activePatch->snapshot);
                    }
                }
            }
        }
    }
    if (!outcome.newlyImpactedEvents.empty() || !outcome.landedIntoLiquidEjecta.empty()) {
        if (auto coupled = coupleBolideImpactsToSeismicsAndFlow(snapshot, outcome); !coupled) {
            return coupled;
        }
    }
    refreshSurfaceDynamicBolidePresentation(snapshot);
    return {};
}

void PlanetControl::refreshSurfaceDynamicBolidePresentation(const engine::planetRun::Snapshot& snapshot) {
    if (!surface_.active) {
        surface_.dynamicVoxels.reset();
        surface_.volumetricPlumes.reset();
        surface_.activeInboundBolide.reset();
        surface_.seismicCameraDisplacementChartMeters = {0.0, 0.0, 0.0};
        surface_.seismicPeakGroundAccelerationMetersPerSecondSquared = 0.0;
        surface_.activeSeismicWaveCount = 0U;
        surface_.activeFissureCount = 0U;
        surface_.activeRockfallBoulderCount = 0U;
        surface_.activeVolumetricPlumeCount = 0U;
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto surfaceView = readSurfaceExplorerView(surface_.explorer, radiusMeters, surface_.relief.get());
    const glm::dvec3 observerWorld =
        surfaceDirectionToWorld(surface_.explorer, surfaceView.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0});
    auto instances = std::make_shared<std::vector<DynamicSurfaceVoxelInstance>>();
    if (liveBolideSystem_) {
        collectDynamicSurfaceVoxelInstances(*liveBolideSystem_, observerWorld, *instances);
        const glm::dvec3 observerDirectionUnit = surfaceGroundDirection(surface_.explorer, radiusMeters);
        surface_.activeInboundBolide = findNearbyInboundBolideWarning(*liveBolideSystem_, observerDirectionUnit);
    } else {
        surface_.activeInboundBolide.reset();
    }
    if (liveSeismicSystem_) {
        engine::seismicMechanics::appendRockfallDynamicVoxelInstances(*liveSeismicSystem_, *instances);
        auto plumes = std::make_shared<std::vector<engine::seismicMechanics::VolumetricPlumeInstance>>();
        engine::seismicMechanics::collectActiveVolumetricPlumeInstances(*liveSeismicSystem_, *plumes);
        surface_.activeVolumetricPlumeCount = plumes->size();
        surface_.volumetricPlumes = plumes->empty() ? nullptr : std::move(plumes);
        surface_.seismicPeakGroundAccelerationMetersPerSecondSquared =
            liveSeismicSystem_->latestObserverGroundMotion.peakGroundAccelerationMetersPerSecondSquared;
        surface_.latestSeismicMagnitude = liveSeismicSystem_->latestStrongestMagnitude;
        surface_.activeSeismicWaveCount = liveSeismicSystem_->activeWaves.size();
        surface_.activeFissureCount =
            liveSeismicSystem_->seismicLedger ? liveSeismicSystem_->seismicLedger->fissures.size() : 0U;
        surface_.activeRockfallBoulderCount = liveSeismicSystem_->rockfallBoulders.size();
    } else {
        surface_.volumetricPlumes.reset();
        surface_.activeVolumetricPlumeCount = 0U;
        surface_.seismicPeakGroundAccelerationMetersPerSecondSquared = 0.0;
        surface_.activeSeismicWaveCount = 0U;
        surface_.activeFissureCount = 0U;
        surface_.activeRockfallBoulderCount = 0U;
    }
    surface_.dynamicVoxels = instances->empty() ? nullptr : std::move(instances);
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

    const ExactBolideTimestamp snapshotTimestamp =
        makeBolideTimestampFromExactSeconds(status.snapshot->sample->time.elapsedSeconds);
    const ExactBolideTimestamp currentEffectiveTimestamp =
        surface_.active ? advanceBolideTimestamp(snapshotTimestamp, surface_.localElapsedSeconds) : snapshotTimestamp;
    const double leadTimeSeconds =
        bolideTimestampDifferenceSeconds(forecast.impactTimestamp, currentEffectiveTimestamp);
    if (leadTimeSeconds <= 0.25) {
        cachedUpcomingBolide_.reset();
        return std::unexpected("This bolide has already impacted.");
    }

    double targetSubSecondRemainder = surface_.active ? surface_.localElapsedSeconds : 0.0;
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
    if (!surface_.active) {
        if (surfaceFlowStore_) {
            surfaceFlowStore_->sessionElapsedSeconds = targetSubSecondRemainder;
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

    surface_.liveTimePlaying = true;
    surface_.localElapsedSeconds = targetSubSecondRemainder;
    if (surfaceFlowStore_) {
        surfaceFlowStore_->sessionElapsedSeconds = targetSubSecondRemainder;
    }

    status = read();
    if (status.snapshot && surface_.relief) {
        synchronizeLiveBolideState(*status.snapshot);
        if (liveBolideSystem_) {
            liveBolideSystem_->forcedWatchEventIdentifier = forecast.eventIdentifier;
            const double atmosphericPressureScale =
                cachedSurfaceMap_ ? cachedSurfaceMap_->surfaceAtmosphericPressureScale : 0.0;
            activateIncomingBolideForForecast(*liveBolideSystem_, forecast, *surface_.relief, atmosphericPressureScale);
        }
        refreshUpcomingBolideForecast(*status.snapshot, status.configuration.seed);
        refreshSurfaceDynamicBolidePresentation(*status.snapshot);
        refreshSurfaceGroundReadings(surface_, status.snapshot->reference.meanSurfaceRadiusMeters);
    }
    surface_.surfaceRevision = ++surfaceRevision_;
    prepared_.reset();
    return {};
}

} // namespace derivean::application
