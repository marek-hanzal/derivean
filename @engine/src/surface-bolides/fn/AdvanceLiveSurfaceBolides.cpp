// Cohesive Day-Time bolide flight & ballistic ejecta integrator (~402 lines): manages deterministic activation,
// exact gravitational approach trajectories, T = 0 crater ledger commits, Stefan-Boltzmann cooling, and settling.
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceBolides {
namespace {

using namespace simulation::crustalImpacts;

[[nodiscard]] bool hasProcessedEvent(const LiveSurfaceBolideSystem& system, std::uint64_t eventIdentifier) noexcept {
    return std::ranges::find(system.processedImpactEventIdentifiers, eventIdentifier) !=
           system.processedImpactEventIdentifiers.end();
}

[[nodiscard]] bool hasActiveIncomingEvent(const LiveSurfaceBolideSystem& system,
                                          std::uint64_t eventIdentifier) noexcept {
    return std::ranges::any_of(system.incomingBolides, [&](const ActiveIncomingBolide& entry) noexcept {
        return entry.forecast.eventIdentifier == eventIdentifier;
    });
}

[[nodiscard]] double evaluateApproachHeatingTemperatureKelvin(double leadTimeSeconds, double impactSpeedMetersPerSecond,
                                                              double atmosphericPressureScale) noexcept {
    const double approachProgress =
        1.0 - evaluateCubicSmoothstep(0.0, localBolideApproachVisibilitySeconds, std::max(leadTimeSeconds, 0.0));
    const double speedScale = std::clamp(impactSpeedMetersPerSecond / 18'000.0, 0.6, 1.6);
    const double vacuumBaseKelvin = 920.0 + 520.0 * approachProgress * speedScale;
    const double atmosphericEntryBoostKelvin =
        atmosphericPressureScale > 0.0
            ? (950.0 * std::min(atmosphericPressureScale, 2.0) * approachProgress * approachProgress * speedScale)
            : 0.0;
    return std::clamp(vacuumBaseKelvin + atmosphericEntryBoostKelvin, 850.0, 2'600.0);
}

void advanceRadiativeEjectaCooling(ActiveBallisticEjectaVoxel& voxel, double deltaSeconds) noexcept {
    const double ambientKelvin = static_cast<double>(voxel.ambientTemperatureKelvin);
    const double currentKelvin = static_cast<double>(voxel.temperatureKelvin);
    const double excessKelvin = currentKelvin - ambientKelvin;
    if (!(excessKelvin > 1.0e-2) || !(deltaSeconds > 0.0)) {
        return;
    }
    // Radiative quench-crust thermal boundary thickness (~0.35 mm incandescent surface skin scaled by voxel size)
    // so glowing yellow-orange fragments (~1,800-2,200 K) cool visibly to cherry red and dark basalt across 5-35 s.
    const double effectiveSkinMeters =
        0.00035 *
        std::sqrt(std::max(static_cast<double>(voxel.voxelEdgeMeters) / localBolideVoxelMinimumEdgeMeters, 1.0));
    const double coolingCoefficient =
        (3.0 * static_cast<double>(voxel.radiativeEmissivity) *
         stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
        (std::max(static_cast<double>(voxel.densityKilogramsPerCubicMeter), 1000.0) *
         std::max(static_cast<double>(voxel.specificHeatJoulesPerKilogramKelvin), 300.0) * effectiveSkinMeters);
    const double initialInverseCube = 1.0 / (excessKelvin * excessKelvin * excessKelvin);
    const double nextExcessKelvin = std::cbrt(1.0 / (initialInverseCube + coolingCoefficient * deltaSeconds));
    voxel.temperatureKelvin = static_cast<float>(ambientKelvin + std::clamp(nextExcessKelvin, 0.0, excessKelvin));
}

} // namespace

void synchronizeLiveSurfaceBolideSystem(LiveSurfaceBolideSystem& system, std::uint64_t runIdentity,
                                        std::uint64_t matterRevision, std::uint64_t planetSeed,
                                        double planetRadiusMeters, double surfaceGravityMetersPerSecondSquared,
                                        double escapeVelocityMetersPerSecond,
                                        const ExactBolideTimestamp& currentTimestamp) {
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
            system.processedImpactEventIdentifiers.clear();
            system.craterLedger.reset();
        } else if (system.craterLedger && !system.craterLedger->craters.empty()) {
            auto updatedLedger = std::make_shared<LiveBolideCraterLedger>(*system.craterLedger);
            updatedLedger->currentTimestamp = system.currentTimestamp;
            system.craterLedger = std::move(updatedLedger);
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

glm::dvec3 evaluateIncomingBolideWorldPositionMeters(const ActiveIncomingBolide& bolide,
                                                     const ExactBolideTimestamp& timestamp,
                                                     double surfaceGravityMetersPerSecondSquared) noexcept {
    const double remainingSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, timestamp));
    const glm::dvec3 normalUnit{bolide.forecast.impactDirectionUnit.coordinateX,
                                bolide.forecast.impactDirectionUnit.coordinateY,
                                bolide.forecast.impactDirectionUnit.coordinateZ};
    const glm::dvec3 localGravityVector = -std::max(surfaceGravityMetersPerSecondSquared, 0.0) * normalUnit;
    return bolide.impactGroundWorldPositionMeters - bolide.impactVelocityWorldMetersPerSecond * remainingSeconds -
           0.5 * localGravityVector * (remainingSeconds * remainingSeconds);
}

void activateIncomingBolideForForecast(LiveSurfaceBolideSystem& system, const UpcomingBolideForecast& forecast,
                                       const surfaceExplorer::SurfaceRelief& relief, double atmosphericPressureScale) {
    if (hasProcessedEvent(system, forecast.eventIdentifier) ||
        hasActiveIncomingEvent(system, forecast.eventIdentifier)) {
        return;
    }
    const glm::dvec3 normalUnit =
        glm::normalize(glm::dvec3{forecast.impactDirectionUnit.coordinateX, forecast.impactDirectionUnit.coordinateY,
                                  forecast.impactDirectionUnit.coordinateZ});
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    double continuousElevationMeters = 0.0;
    const auto surfaceSample =
        surfaceExplorer::sampleSurfaceReliefWithHint(relief, normalUnit, triangleHint, &continuousElevationMeters);
    const double groundElevationMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(surfaceSample.column);
    const glm::dvec3 impactGroundWorldPositionMeters = normalUnit * (system.planetRadiusMeters + groundElevationMeters);

    core::Vector3Double downrangeCore{};
    core::Vector3Double crossrangeCore{};
    computeImpactDownrangeAxes(forecast.impactDirectionUnit, forecast.impactAzimuthRadians, downrangeCore,
                               crossrangeCore);
    const glm::dvec3 downrangeUnit{downrangeCore.coordinateX, downrangeCore.coordinateY, downrangeCore.coordinateZ};
    const glm::dvec3 velocityDirection = glm::normalize(downrangeUnit * std::cos(forecast.impactAngleRadians) -
                                                        normalUnit * std::sin(forecast.impactAngleRadians));

    std::uint64_t hashState = advanceDeterministicImpactHash(system.planetSeed ^ forecast.eventIdentifier);
    const glm::dvec3 spinAxis = glm::normalize(glm::dvec3{
        hashToUnitOpenClosedDouble(hashState) * 2.0 - 1.0,
        hashToUnitOpenClosedDouble(advanceDeterministicImpactHash(hashState)) * 2.0 - 1.0,
        hashToUnitOpenClosedDouble(advanceDeterministicImpactHash(hashState + 13U)) * 2.0 - 1.0,
    });
    const double spinRate = 0.8 + 2.4 * hashToUnitOpenClosedDouble(advanceDeterministicImpactHash(hashState + 29U));
    const double leadTimeSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(forecast.impactTimestamp, system.currentTimestamp));

    ActiveIncomingBolide entry{
        .forecast = forecast,
        .impactGroundWorldPositionMeters = impactGroundWorldPositionMeters,
        .impactVelocityWorldMetersPerSecond = velocityDirection * forecast.impactSpeedMetersPerSecond,
        .currentWorldPositionMeters = impactGroundWorldPositionMeters,
        .spinAxisUnit = glm::length(spinAxis) > 0.1 ? spinAxis : glm::dvec3{0.0, 1.0, 0.0},
        .spinRateRadiansPerSecond = spinRate,
        .groundElevationMeters = groundElevationMeters,
        .surfaceTemperatureKelvin = evaluateApproachHeatingTemperatureKelvin(
            leadTimeSeconds, forecast.impactSpeedMetersPerSecond, atmosphericPressureScale),
        .voxelMatteAlbedoRgb =
            forecast.isMetallicIron ? glm::vec3{0.165f, 0.170f, 0.180f} : glm::vec3{0.135f, 0.125f, 0.115f},
        .clusterVoxels =
            buildBolideClusterVoxels(system.planetSeed ^ forecast.eventIdentifier, forecast.projectileDiameterMeters),
        .impacted = false,
    };
    entry.currentWorldPositionMeters = evaluateIncomingBolideWorldPositionMeters(
        entry, system.currentTimestamp, system.surfaceGravityMetersPerSecondSquared);
    system.incomingBolides.push_back(std::move(entry));
    ++system.visualRevision;
}

LiveSurfaceBolideStepOutcome advanceLiveSurfaceBolideSystem(LiveSurfaceBolideSystem& system,
                                                            const ExactBolideTimestamp& targetTimestamp,
                                                            const surfaceExplorer::SurfaceRelief& relief,
                                                            const LocalImpactTargetProperties& defaultTarget,
                                                            const BolideSpeciesCatalog& speciesCatalog,
                                                            double atmosphericPressureScale) {
    LiveSurfaceBolideStepOutcome outcome{};
    const double totalDeltaSeconds = bolideTimestampDifferenceSeconds(targetTimestamp, system.currentTimestamp);
    if (!system.initialized || !(totalDeltaSeconds > 0.0)) {
        return outcome;
    }

    // Activate any bolide arriving within [currentTimestamp, targetTimestamp + visibilityWindow].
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
    };
    const auto upcomingEvents = forecastUpcomingBolideImpacts(scanQuery);
    const ExactBolideTimestamp activationHorizon =
        advanceBolideTimestamp(targetTimestamp, localBolideApproachVisibilitySeconds);
    for (const auto& forecast : upcomingEvents) {
        if (forecast.impactTimestamp <= activationHorizon) {
            activateIncomingBolideForForecast(system, forecast, relief, atmosphericPressureScale);
        }
    }

    const int substepCount = std::max(1, static_cast<int>(std::ceil(totalDeltaSeconds / 0.05)));
    const double substepSeconds = totalDeltaSeconds / static_cast<double>(substepCount);
    const std::int64_t previousThermalBucket =
        system.currentTimestamp.wholeSeconds / static_cast<std::int64_t>(craterFloorThermalCoolingBucketSeconds);

    std::shared_ptr<LiveBolideCraterLedger> mutableLedger;
    surfaceExplorer::SurfaceRelief effectiveRelief = relief;
    const auto ensureMutableLedger = [&]() -> LiveBolideCraterLedger& {
        if (!mutableLedger) {
            mutableLedger = system.craterLedger ? std::make_shared<LiveBolideCraterLedger>(*system.craterLedger)
                                                : std::make_shared<LiveBolideCraterLedger>();
        }
        return *mutableLedger;
    };

    for (int stepIndex = 0; stepIndex < substepCount; ++stepIndex) {
        system.currentTimestamp = (stepIndex + 1 == substepCount)
                                      ? targetTimestamp
                                      : advanceBolideTimestamp(system.currentTimestamp, substepSeconds);

        for (auto& bolide : system.incomingBolides) {
            if (bolide.impacted) {
                continue;
            }
            const double remainingSeconds =
                bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, system.currentTimestamp);
            bolide.currentWorldPositionMeters = evaluateIncomingBolideWorldPositionMeters(
                bolide, system.currentTimestamp, system.surfaceGravityMetersPerSecondSquared);
            bolide.surfaceTemperatureKelvin = evaluateApproachHeatingTemperatureKelvin(
                remainingSeconds, bolide.forecast.impactSpeedMetersPerSecond, atmosphericPressureScale);

            if (remainingSeconds <= 0.0) {
                bolide.impacted = true;
                bolide.currentWorldPositionMeters = bolide.impactGroundWorldPositionMeters;
                system.processedImpactEventIdentifiers.push_back(bolide.forecast.eventIdentifier);

                const glm::dvec3 impactDirection{bolide.forecast.impactDirectionUnit.coordinateX,
                                                 bolide.forecast.impactDirectionUnit.coordinateY,
                                                 bolide.forecast.impactDirectionUnit.coordinateZ};
                std::uint32_t sampleHint = surfaceExplorer::invalidDelaunayTriangleHint;
                const auto surfaceSample =
                    surfaceExplorer::sampleSurfaceReliefWithHint(effectiveRelief, impactDirection, sampleHint);
                const double ambientKelvin = surfaceSample.surfaceTemperatureKelvin > 0.0f
                                                 ? static_cast<double>(surfaceSample.surfaceTemperatureKelvin)
                                                 : defaultTarget.surfaceSkinTemperatureKelvin;

                if (bolide.forecast.hitsSolidCrust && bolide.forecast.predictedCrater.rimRadiusMeters > 0.0f) {
                    PersistentBolideCraterEdit craterEdit =
                        buildPersistentBolideCraterEdit(bolide.forecast, system.planetRadiusMeters, ambientKelvin,
                                                        surfaceSample.matteAlbedoRgb, speciesCatalog);
                    auto& ledger = ensureMutableLedger();
                    if (ledger.craters.size() >= maximumPersistentLiveBolideCraters) {
                        ledger.craters.erase(ledger.craters.begin());
                    }
                    ledger.craters.push_back(craterEdit);
                    ++ledger.ledgerRevision;
                    ledger.currentTimestamp = system.currentTimestamp;
                    effectiveRelief.liveBolideCraters = mutableLedger;
                    outcome.craterLedgerChanged = true;
                    outcome.newlyImpactedCraters.push_back(std::move(craterEdit));
                }

                spawnBallisticEjectaVoxels(system.planetSeed, bolide.forecast, bolide.impactGroundWorldPositionMeters,
                                           system.surfaceGravityMetersPerSecondSquared, ambientKelvin,
                                           surfaceSample.matteAlbedoRgb, speciesCatalog, system.ejectaVoxels);
            }
        }

        std::uint32_t terrainHint = surfaceExplorer::invalidDelaunayTriangleHint;
        for (auto& ejecta : system.ejectaVoxels) {
            ejecta.ageSeconds += substepSeconds;
            advanceRadiativeEjectaCooling(ejecta, substepSeconds);
            if (ejecta.settled) {
                continue;
            }
            const double radiusNow = glm::length(ejecta.worldPositionMeters);
            const glm::dvec3 unitNormal =
                radiusNow > 1.0 ? (ejecta.worldPositionMeters / radiusNow) : glm::dvec3{0.0, 1.0, 0.0};
            ejecta.worldVelocityMetersPerSecond -=
                unitNormal * (system.surfaceGravityMetersPerSecondSquared * substepSeconds);
            ejecta.worldPositionMeters += ejecta.worldVelocityMetersPerSecond * substepSeconds;
            ejecta.spinAngleRadians = static_cast<float>(
                std::remainder(static_cast<double>(ejecta.spinAngleRadians) +
                                   static_cast<double>(ejecta.spinRateRadiansPerSecond) * substepSeconds,
                               2.0 * std::numbers::pi));

            if (ejecta.ageSeconds > 0.12) {
                const double nextRadius = glm::length(ejecta.worldPositionMeters);
                const glm::dvec3 nextUnit = nextRadius > 1.0 ? (ejecta.worldPositionMeters / nextRadius) : unitNormal;
                const auto groundSample =
                    surfaceExplorer::sampleSurfaceReliefWithHint(effectiveRelief, nextUnit, terrainHint);
                const double groundElevationMeters =
                    surfaceExplorer::surfaceVoxelColumnElevationMeters(groundSample.column);
                const double floorRadiusMeters = system.planetRadiusMeters + groundElevationMeters +
                                                 0.5 * static_cast<double>(ejecta.voxelEdgeMeters);
                if (nextRadius <= floorRadiusMeters) {
                    ejecta.worldPositionMeters = nextUnit * floorRadiusMeters;
                    const double radialSpeed = glm::dot(ejecta.worldVelocityMetersPerSecond, nextUnit);
                    if (ejecta.bounceCount >= 1U || std::abs(radialSpeed) < 4.5) {
                        ejecta.worldVelocityMetersPerSecond = {0.0, 0.0, 0.0};
                        ejecta.spinRateRadiansPerSecond = 0.0f;
                        ejecta.settled = true;
                    } else {
                        const glm::dvec3 tangentialVelocity =
                            ejecta.worldVelocityMetersPerSecond - nextUnit * radialSpeed;
                        ejecta.worldVelocityMetersPerSecond =
                            tangentialVelocity * 0.42 + nextUnit * (-0.18 * radialSpeed);
                        ejecta.spinRateRadiansPerSecond *= 0.45f;
                        ++ejecta.bounceCount;
                    }
                }
            }
        }
    }

    std::erase_if(system.incomingBolides, [](const ActiveIncomingBolide& entry) noexcept {
        return entry.impacted;
    });
    std::erase_if(system.ejectaVoxels, [](const ActiveBallisticEjectaVoxel& entry) noexcept {
        return entry.ageSeconds >= entry.maximumLifetimeSeconds;
    });

    const std::int64_t nextThermalBucket =
        system.currentTimestamp.wholeSeconds / static_cast<std::int64_t>(craterFloorThermalCoolingBucketSeconds);
    const LiveBolideCraterLedger* activeLedgerPointer = mutableLedger ? mutableLedger.get() : system.craterLedger.get();
    const bool hasWarmCrater = anyLiveBolideCraterVisiblyIncandescent(activeLedgerPointer, system.currentTimestamp);
    if (mutableLedger || hasWarmCrater) {
        auto& ledger = ensureMutableLedger();
        ledger.currentTimestamp = system.currentTimestamp;
        if (hasWarmCrater && nextThermalBucket > previousThermalBucket) {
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
        const glm::dvec3 impactUnit{bolide.forecast.impactDirectionUnit.coordinateX,
                                    bolide.forecast.impactDirectionUnit.coordinateY,
                                    bolide.forecast.impactDirectionUnit.coordinateZ};
        const double dotProduct = std::clamp(glm::dot(observerDirectionUnit, impactUnit), -1.0, 1.0);
        const double surfaceDistanceMeters = system.planetRadiusMeters * std::acos(dotProduct);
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
