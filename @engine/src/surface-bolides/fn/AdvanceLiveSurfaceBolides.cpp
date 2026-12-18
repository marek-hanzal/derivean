// Cohesive Day-Time bolide flight & closed-form ballistic ejecta integrator (~774 lines): enforces strict 250 km
// observer horizon gating, zero-rotation local voxel grid alignment, Maxwell (1977) quantized excavation ramps,
// liquid-impact & liquid-landing conservation handoff, closed-form gravity parabolas, and Stefan-Boltzmann cooling.
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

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
            system.forcedWatchEventIdentifier = 0U;
            system.processedImpactEventIdentifiers.clear();
            system.processedImpactEventIdentifierIndex.clear();
            system.craterLedger.reset();
        } else if (system.craterLedger && hasActiveLiveBolideCraters(system.craterLedger.get())) {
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
    const glm::dvec3 impactGroundWorldPositionMeters = normalUnit * (system.planetRadiusMeters + groundElevationMeters);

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
    simulation::history::CausalHistoryLedger* historyLedger) {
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

    for (auto& bolide : system.incomingBolides) {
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
            bolide.currentWorldPositionMeters = bolide.impactGroundWorldPositionMeters;
            recordProcessedImpactEvent(system, bolide.forecast.eventIdentifier);
            if (system.forcedWatchEventIdentifier == bolide.forecast.eventIdentifier) {
                system.forcedWatchEventIdentifier = 0U;
            }

            std::uint64_t bolideEntryEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
            if (effectiveHistoryLedger != nullptr) {
                const simulation::history::HistoryEventRecord bolideEntryEvent{
                    .domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
                    .eventKind = simulation::history::HistoryEventKind::BolideEntry,
                    .position =
                        simulation::history::HistoryPosition{
                            .runIdentifier = system.sourceRunIdentity,
                            .exactTimeSeconds =
                                simulation::time::ExactSeconds{bolide.forecast.impactTimestamp.wholeSeconds},
                            .clockModeIdentifier = 1U,
                        },
                    .carrier =
                        simulation::history::CarrierReference{
                            .carrierKind = simulation::history::CarrierKind::BolideBody,
                        },
                    .primaryQuantity = bolide.forecast.projectileMassKilograms,
                    .secondaryQuantity = bolide.forecast.kineticEnergyJoules,
                };
                if (const auto recordedEntry = effectiveHistoryLedger->recordEvent(bolideEntryEvent); recordedEntry) {
                    bolideEntryEventIdentifier = *recordedEntry;
                }
            }

            const double surfaceDistanceMeters = computeSurfaceDistanceMeters(
                normalizedObserver, bolide.forecast.impactDirectionUnit, system.planetRadiusMeters);
            const auto nonBlockingOptions = makeNonBlockingHorizonSamplingOptions(surfaceDistanceMeters);
            const regionalCrustCascade::RegionalCascadeSamplingOptions* samplingOptions =
                bolide.usesAuthoritativeRelief ? nullptr : &nonBlockingOptions;
            const glm::dvec3 impactDirection{bolide.forecast.impactDirectionUnit.coordinateX,
                                             bolide.forecast.impactDirectionUnit.coordinateY,
                                             bolide.forecast.impactDirectionUnit.coordinateZ};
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
            const bool hitMobileLiquidSurface =
                (localMobileFluidDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
                !bolide.forecast.hitsSolidCrust;

            LiveBolideImpactEventRecord impactRecord{
                .forecast = bolide.forecast,
                .impactGroundWorldPositionMeters = bolide.impactGroundWorldPositionMeters,
                .ambientTemperatureKelvin = ambientKelvin,
                .peakShockTemperatureKelvin = bolide.forecast.predictedPeakShockFloorTemperatureKelvin,
                .shockThermalEnergyJoules =
                    0.35 * bolide.forecast.kineticEnergyJoules *
                    (0.40 + 0.60 * std::clamp(std::sin(bolide.forecast.impactAngleRadians), 0.05, 1.0)),
                .localMobileFluidDepthMeters = localMobileFluidDepthMeters,
                .targetMatteAlbedoRgb = surfaceSample.matteAlbedoRgb,
                .hitMobileLiquidSurface = hitMobileLiquidSurface,
            };

            std::optional<std::size_t> createdCraterLedgerIndex;
            std::uint64_t craterHistoryEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
            if (!hitMobileLiquidSurface && bolide.forecast.hitsSolidCrust &&
                bolide.forecast.predictedCrater.rimRadiusMeters > 0.0f) {
                PersistentBolideCraterEdit craterEdit = buildPersistentBolideCraterEdit(
                    bolide.forecast, system.planetRadiusMeters, ambientKelvin, surfaceSample.matteAlbedoRgb,
                    speciesCatalog, system.surfaceGravityMetersPerSecondSquared);
                craterEdit.lastCommittedExcavationStep =
                    evaluateBolideCraterExcavationStep(craterEdit, system.currentTimestamp);
                craterEdit.causeEventIdentifier = bolideEntryEventIdentifier;
                auto& ledger = ensureMutableLedger();
                const std::size_t nextCraterIndex = ledger.craters.size();
                if (effectiveHistoryLedger != nullptr) {
                    const simulation::history::HistoryEventRecord craterEvent{
                        .causeEventIdentifier = bolideEntryEventIdentifier,
                        .domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
                        .eventKind = simulation::history::HistoryEventKind::CraterFormation,
                        .position =
                            simulation::history::HistoryPosition{
                                .runIdentifier = system.sourceRunIdentity,
                                .exactTimeSeconds =
                                    simulation::time::ExactSeconds{craterEdit.impactTimestamp.wholeSeconds},
                                .clockModeIdentifier = 1U,
                            },
                        .carrier =
                            simulation::history::CarrierReference{
                                .carrierKind = simulation::history::CarrierKind::SurfaceTile,
                            },
                        .primaryQuantity = static_cast<double>(craterEdit.crater.rimRadiusMeters),
                        .secondaryQuantity = craterEdit.shockThermalEnergyJoules,
                        .payloadChannelIndex = nextCraterIndex,
                    };
                    if (const auto recordedCrater = effectiveHistoryLedger->recordEvent(craterEvent); recordedCrater) {
                        craterHistoryEventIdentifier = *recordedCrater;
                        craterEdit.historyEventIdentifier = craterHistoryEventIdentifier;
                    }
                }
                if (const auto appendedCraterIndex = ledger.craters.append(craterEdit); appendedCraterIndex) {
                    createdCraterLedgerIndex = *appendedCraterIndex;
                    ledger.currentTimestamp = system.currentTimestamp;
                    effectiveRelief.liveBolideCraters = mutableLedger;
                    ledgerGeometryModified = true;
                    impactRecord.craterEdit = craterEdit;
                    outcome.newlyImpactedCraters.push_back(std::move(craterEdit));
                }
            }
            outcome.newlyImpactedEvents.push_back(std::move(impactRecord));

            // Pre-target ejecta landing heights against the post-excavation crater relief (0.000000 m landing snap).
            surfaceExplorer::SurfaceRelief postExcavationRelief = effectiveRelief;
            if (effectiveRelief.liveBolideCraters) {
                auto finishedLedger = std::make_shared<LiveBolideCraterLedger>(*effectiveRelief.liveBolideCraters);
                finishedLedger->currentTimestamp =
                    advanceBolideTimestamp(system.currentTimestamp, craterExcavationMaximumDurationSeconds + 1.0);
                postExcavationRelief.liveBolideCraters = std::move(finishedLedger);
            }
            const std::size_t ejectaCountBeforeSpawn = system.ejectaVoxels.size();
            spawnBallisticEjectaVoxels(system.planetSeed, bolide.forecast, bolide.forecast.impactTimestamp,
                                       bolide.impactGroundWorldPositionMeters, system.planetRadiusMeters,
                                       system.surfaceGravityMetersPerSecondSquared, ambientKelvin,
                                       surfaceSample.matteAlbedoRgb, speciesCatalog, postExcavationRelief,
                                       system.ejectaVoxels, samplingOptions);
            const std::uint64_t ejectaCauseIdentifier =
                craterHistoryEventIdentifier != simulation::history::invalidHistoryEventIdentifier
                    ? craterHistoryEventIdentifier
                    : bolideEntryEventIdentifier;
            for (std::size_t ejectaIndex = std::min(ejectaCountBeforeSpawn, system.ejectaVoxels.size());
                 ejectaIndex < system.ejectaVoxels.size(); ++ejectaIndex) {
                system.ejectaVoxels[ejectaIndex].causeHistoryEventIdentifier = ejectaCauseIdentifier;
            }

            // Conserve excavated + projectile volume strictly across analytical crater + discrete ballistic ejecta:
            //   -V_bowl + analyticalEjectaVolumeScale * V_rim + V_discreteEjecta == V_projectile (zero 30x
            //   fabrication).
            if (createdCraterLedgerIndex.has_value() && mutableLedger &&
                *createdCraterLedgerIndex < mutableLedger->craters.size()) {
                const double cellAreaSquareMeters = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
                double spawnedDiscreteEjectaVolumeCubicMeters = 0.0;
                const std::size_t firstSpawnedIndex = std::min(ejectaCountBeforeSpawn, system.ejectaVoxels.size());
                for (std::size_t ejectaIndex = firstSpawnedIndex; ejectaIndex < system.ejectaVoxels.size();
                     ++ejectaIndex) {
                    const auto& spawned = system.ejectaVoxels[ejectaIndex];
                    const std::uint8_t span = std::clamp<std::uint8_t>(spawned.targetSpanCells, 1U, 4U);
                    const std::size_t footprintCells = static_cast<std::size_t>(span) * static_cast<std::size_t>(span);
                    for (std::size_t cellSlot = 0U; cellSlot < footprintCells; ++cellSlot) {
                        spawnedDiscreteEjectaVolumeCubicMeters +=
                            static_cast<double>(std::max(spawned.targetCellAddedHeightMeters[cellSlot], 0.0f)) *
                            cellAreaSquareMeters;
                    }
                }
                auto& committedCrater = mutableLedger->craters[*createdCraterLedgerIndex];
                const double analyticalPositiveRimVolumeCubicMeters =
                    simulation::crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(committedCrater.crater);
                const double projectileVolumeCubicMeters =
                    bolide.forecast.projectileMassKilograms /
                    std::max(bolide.forecast.projectileDensityKilogramsPerCubicMeter, 1.0);
                if (analyticalPositiveRimVolumeCubicMeters > 1.0e-6) {
                    const double maximumDiscreteEjectaVolume =
                        projectileVolumeCubicMeters + 0.85 * analyticalPositiveRimVolumeCubicMeters;
                    if (spawnedDiscreteEjectaVolumeCubicMeters > maximumDiscreteEjectaVolume &&
                        spawnedDiscreteEjectaVolumeCubicMeters > 0.0) {
                        const double heightScale = maximumDiscreteEjectaVolume / spawnedDiscreteEjectaVolumeCubicMeters;
                        for (std::size_t ejectaIndex = firstSpawnedIndex; ejectaIndex < system.ejectaVoxels.size();
                             ++ejectaIndex) {
                            auto& spawned = system.ejectaVoxels[ejectaIndex];
                            for (float& cellAddedHeight : spawned.targetCellAddedHeightMeters) {
                                cellAddedHeight =
                                    static_cast<float>(static_cast<double>(cellAddedHeight) * heightScale);
                            }
                        }
                        spawnedDiscreteEjectaVolumeCubicMeters = maximumDiscreteEjectaVolume;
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
            auto& ledger = ensureMutableLedger();
            commitLandedBallisticEjectaIntoLedger(ledger, ejecta, system.planetRadiusMeters, effectiveHistoryLedger,
                                                  system.sourceRunIdentity);
            ledgerGeometryModified = true;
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
                const double edgeMeters = static_cast<double>(ejecta.voxelEdgeMeters);
                const double volumeCubicMeters = edgeMeters * edgeMeters * edgeMeters;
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
                auto& ledger = ensureMutableLedger();
                commitLandedBallisticEjectaIntoLedger(ledger, ejecta, system.planetRadiusMeters);
                ledgerGeometryModified = true;
                ejecta.settled = true;
            }
        }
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

void resolveLandedLiquidEjectaHandoff(LiveSurfaceBolideSystem& system,
                                      std::span<const LandedLiquidEjectaPacket> landedPackets,
                                      std::span<const std::uint8_t> absorbedByFlowPatch, bool& craterLedgerChangedOut,
                                      simulation::history::CausalHistoryLedger* historyLedger) {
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
            commitLandedBallisticEjectaIntoLedger(ledger, ejecta, system.planetRadiusMeters, effectiveHistoryLedger,
                                                  system.sourceRunIdentity);
            craterLedgerChangedOut = true;
        }
        ejecta.pendingLiquidAbsorption = false;
        ejecta.settled = true;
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
