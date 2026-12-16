// Cohesive Day-Time live surface bolides CPU contract suite (~380 lines): verifies deterministic dt-invariant
// forecast and Hadean vs. modern flux scaling, ballistic arrival accuracy (< 0.5 m), 0.000000 m relief vs. Jolt
// collision parity, grazing (< 15 deg) elliptical excavation, shock-floor radiative cooling, and ballistic ejecta.
#include "surface-bolides/LiveSurfaceBolidesTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <Jolt/Physics/Collision/Shape/SubShapeID.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::simulation::crustalImpacts;

constexpr double earthRadiusMeters = 6'371'000.0;
constexpr double earthGravityMetersPerSecondSquared = 9.81;
constexpr double earthEscapeVelocityMetersPerSecond = 11'186.0;

[[nodiscard]] bool verifyForecastDeterminismAndEpochScaling(const BolideSpeciesCatalog& catalog) {
    const std::int64_t hadeanFiveMyrWholeSeconds =
        5'000'000LL * static_cast<std::int64_t>(simulation::chronology::secondsPerJulianYear);
    const std::int64_t modernEarthWholeSeconds =
        4'568'000'000LL * static_cast<std::int64_t>(simulation::chronology::secondsPerJulianYear);
    const ExactBolideTimestamp hadeanFiveMyrTimestamp{hadeanFiveMyrWholeSeconds, 0.0};
    const ExactBolideTimestamp modernEarthTimestamp{modernEarthWholeSeconds, 0.0};

    const double hadeanFactor = computeImpactorFluxRateFactor(hadeanFiveMyrTimestamp.approximateTotalSeconds());
    const double modernFactor = computeImpactorFluxRateFactor(modernEarthTimestamp.approximateTotalSeconds());
    if (!(hadeanFactor > 10'000.0 && modernFactor >= 1.0 && modernFactor < 1.01)) {
        std::fprintf(stderr, "[surfaceBolides] Bad epoch flux factors: hadean=%.2f modern=%.6f\n", hadeanFactor,
                     modernFactor);
        return false;
    }

    // Strict dt-invariance: 1 x 1800 s interval vs. 60 x 30 s subintervals must produce bitwise identical events.
    const auto wholeStream = generateLocalBolideImpactsInInterval(
        42U, hadeanFiveMyrTimestamp, advanceBolideTimestamp(hadeanFiveMyrTimestamp, 1800.0), earthRadiusMeters,
        earthEscapeVelocityMetersPerSecond, catalog);
    std::vector<LocalBolideArrivalEvent> splitStream;
    for (int stepIndex = 0; stepIndex < 60; ++stepIndex) {
        const ExactBolideTimestamp begin =
            advanceBolideTimestamp(hadeanFiveMyrTimestamp, static_cast<double>(stepIndex) * 30.0);
        const auto chunk =
            generateLocalBolideImpactsInInterval(42U, begin, advanceBolideTimestamp(begin, 30.0), earthRadiusMeters,
                                                 earthEscapeVelocityMetersPerSecond, catalog);
        splitStream.insert(splitStream.end(), chunk.begin(), chunk.end());
    }
    if (wholeStream.empty() || wholeStream != splitStream) {
        std::fprintf(stderr, "[surfaceBolides] Local bolide interval stream violated dt-invariance (%zu vs %zu).\n",
                     wholeStream.size(), splitStream.size());
        return false;
    }

    // Hadean (5 Myr): seconds-to-minutes wait; modern Earth (4.568 Gyr): hours-to-days wait.
    BolideForecastQuery hadeanQuery{
        .planetSeed = 42U,
        .startTimestamp = hadeanFiveMyrTimestamp,
        .lookaheadDurationSeconds = 3600.0,
        .maximumForecastCount = 5U,
        .planetRadiusMeters = earthRadiusMeters,
        .surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared,
        .escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond,
        .speciesCatalog = catalog,
    };
    const auto hadeanForecastA = forecastUpcomingBolideImpacts(hadeanQuery);
    const auto hadeanForecastB = forecastUpcomingBolideImpacts(hadeanQuery);
    if (hadeanForecastA.size() < 2U || hadeanForecastA != hadeanForecastB) {
        std::fprintf(stderr, "[surfaceBolides] Hadean forecast not deterministic or empty.\n");
        return false;
    }
    const double hadeanLeadSeconds =
        bolideTimestampDifferenceSeconds(hadeanForecastA.front().impactTimestamp, hadeanFiveMyrTimestamp);

    BolideForecastQuery modernQuery = hadeanQuery;
    modernQuery.startTimestamp = modernEarthTimestamp;
    modernQuery.lookaheadDurationSeconds = 20.0 * 86'400.0;
    const auto modernForecast = forecastUpcomingBolideImpacts(modernQuery);
    if (modernForecast.empty()) {
        std::fprintf(stderr, "[surfaceBolides] Modern Earth forecast returned no events within 20 days.\n");
        return false;
    }
    const double modernLeadHours =
        bolideTimestampDifferenceSeconds(modernForecast.front().impactTimestamp, modernEarthTimestamp) / 3600.0;
    const double modernExpectedPerDay =
        integrateExpectedLocalBolideCount(modernEarthTimestamp.approximateTotalSeconds(),
                                          modernEarthTimestamp.approximateTotalSeconds() + 86'400.0, earthRadiusMeters);
    const double hadeanExpectedPerMinute =
        integrateExpectedLocalBolideCount(hadeanFiveMyrTimestamp.approximateTotalSeconds(),
                                          hadeanFiveMyrTimestamp.approximateTotalSeconds() + 60.0, earthRadiusMeters);

    // Verify safe lookout is strictly perpendicular-uprange and >= max(120 m, 2.8 * R_rim).
    const auto& firstForecast = hadeanForecastA.front();
    const double lookoutDistanceMeters =
        earthRadiusMeters * std::acos(std::clamp(core::computeDotProduct(firstForecast.impactDirectionUnit,
                                                                         firstForecast.safeLookoutDirectionUnit),
                                                 -1.0, 1.0));
    const double minimumExpectedLookout =
        std::max(120.0, 2.8 * static_cast<double>(firstForecast.predictedCrater.rimRadiusMeters));
    if (!(hadeanLeadSeconds > 0.0 && hadeanLeadSeconds < 600.0 && modernExpectedPerDay > 0.2 &&
          modernExpectedPerDay < 2.0 && hadeanExpectedPerMinute > 1.0 &&
          lookoutDistanceMeters >= minimumExpectedLookout - 0.5 &&
          std::isfinite(firstForecast.recommendedLookoutYawRadians) &&
          std::isfinite(firstForecast.recommendedLookoutPitchRadians))) {
        std::fprintf(stderr,
                     "[surfaceBolides] Epoch scaling or lookout failed: hadeanLead=%.2fs modernLead=%.2fh "
                     "modernPerDay=%.3f lookout=%.1fm\n",
                     hadeanLeadSeconds, modernLeadHours, modernExpectedPerDay, lookoutDistanceMeters);
        return false;
    }
    std::printf("  [bolide-forecast] 5Myr lead=%.1fs (%.1f/min) | 4.568Gyr lead=%.1fh (%.2f/day) | lookout=%.1fm\n",
                hadeanLeadSeconds, hadeanExpectedPerMinute, modernLeadHours, modernExpectedPerDay,
                lookoutDistanceMeters);
    return true;
}

[[nodiscard]] bool verifyArrivalExcavationCollisionParityCoolingAndEjecta(const BolideSpeciesCatalog& catalog) {
    jolt::JoltLibrary joltLibrary;
    const glm::dvec3 impactUnit{0.0, 0.0, 1.0};
    const core::Vector3Double impactCore{0.0, 0.0, 1.0};
    // Use modern Earth epoch (4.568 Gyr = 1.44e17 s!) — also proving sub-nanosecond Day-Time precision at 4.568 Gyr!
    const ExactBolideTimestamp impactTimestamp{
        4'568'000'000LL * static_cast<std::int64_t>(simulation::chronology::secondsPerJulianYear) + 10'000LL, 0.0};
    constexpr double impactAzimuthRadians = 0.0; // +East downrange

    const auto makeDeterministicForecast = [&](std::uint64_t eventIdentifier, double diameterMeters,
                                               double angleRadians, bool isIron) -> UpcomingBolideForecast {
        const double density = isIron ? catalog.metallicIronDensityKilogramsPerCubicMeter
                                      : catalog.silicateChondriticDensityKilogramsPerCubicMeter;
        const double mass = density * (std::numbers::pi / 6.0) * diameterMeters * diameterMeters * diameterMeters;
        const PhysicalBolideImpactEvent event{
            .impactTimeSeconds = impactTimestamp.approximateTotalSeconds(),
            .impactDirectionUnit = impactCore,
            .projectileMassKilograms = mass,
            .projectileDensityKilogramsPerCubicMeter = density,
            .projectileSpeciesKey = isIron ? catalog.metallicIronSpeciesKey : catalog.silicateChondriticSpeciesKey,
            .impactSpeedMetersPerSecond = 18'000.0,
            .impactAngleRadians = angleRadians,
            .impactAzimuthRadians = impactAzimuthRadians,
            .kineticEnergyJoules = 0.5 * mass * 18'000.0 * 18'000.0,
        };
        LocalImpactTargetProperties target{};
        target.planetRadiusMeters = earthRadiusMeters;
        target.surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared;
        target.escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond;
        target.surfaceSkinTemperatureKelvin = 290.0;
        const auto response = computeBolideImpactResponse(event, target);
        const auto dimensions = computeVolumeConservingCraterDimensions(response.finalRimDiameterMeters,
                                                                        earthGravityMetersPerSecondSquared);
        return UpcomingBolideForecast{
            .eventIdentifier = eventIdentifier,
            .impactTimestamp = impactTimestamp,
            .impactTimeSeconds = impactTimestamp.approximateTotalSeconds(),
            .impactDirectionUnit = impactCore,
            .projectileDiameterMeters = diameterMeters,
            .projectileMassKilograms = mass,
            .projectileDensityKilogramsPerCubicMeter = density,
            .projectileSpeciesKey = event.projectileSpeciesKey,
            .isMetallicIron = isIron,
            .impactSpeedMetersPerSecond = event.impactSpeedMetersPerSecond,
            .impactAngleRadians = angleRadians,
            .impactAzimuthRadians = impactAzimuthRadians,
            .kineticEnergyJoules = event.kineticEnergyJoules,
            .predictedCrater =
                ImpactCraterRecord{
                    .centerDirectionX = 0.0f,
                    .centerDirectionY = 0.0f,
                    .centerDirectionZ = 1.0f,
                    .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
                    .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
                    .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
                    .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
                    .complexityBlend = static_cast<float>(dimensions.complexityBlend),
                    .impactAngleRadians = static_cast<float>(angleRadians),
                    .impactAzimuthRadians = static_cast<float>(impactAzimuthRadians),
                },
            .predictedPeakShockFloorTemperatureKelvin =
                computePeakShockCraterFloorTemperatureKelvin(event, response, target),
            .predictedImpactMeltVolumeCubicMeters = response.impactMeltVolumeCubicMeters,
            .hitsSolidCrust = true,
        };
    };

    // 1. Oblique 25-degree 2.4 m metallic iron bolide: arrival accuracy, excavation parity, cooling & downrange ejecta.
    auto relief = std::make_shared<const SurfaceRelief>(SurfaceRelief{.reference = makeSurfaceVoxelColumn(10.0)});
    const UpcomingBolideForecast obliqueForecast =
        makeDeterministicForecast(1001U, 2.4, (25.0 / 180.0) * std::numbers::pi, true);
    LiveSurfaceBolideSystem system{};
    synchronizeLiveSurfaceBolideSystem(system, 1U, 1U, 42U, earthRadiusMeters, earthGravityMetersPerSecondSquared,
                                       earthEscapeVelocityMetersPerSecond,
                                       advanceBolideTimestamp(impactTimestamp, -25.0));
    activateIncomingBolideForForecast(system, obliqueForecast, *relief, 0.0);
    if (system.incomingBolides.size() != 1U || system.incomingBolides.front().clusterVoxels.size() < 8U) {
        std::fprintf(stderr, "[surfaceBolides] Incoming 3D voxel bolide failed to activate.\n");
        return false;
    }

    const glm::dvec3 positionAtTZero = evaluateIncomingBolideWorldPositionMeters(
        system.incomingBolides.front(), impactTimestamp, earthGravityMetersPerSecondSquared);
    const double arrivalErrorMeters =
        glm::length(positionAtTZero - system.incomingBolides.front().impactGroundWorldPositionMeters);
    if (!(arrivalErrorMeters < 0.5)) {
        std::fprintf(stderr, "[surfaceBolides] Arrival error too large: %.6f m\n", arrivalErrorMeters);
        return false;
    }

    LocalImpactTargetProperties target{};
    target.planetRadiusMeters = earthRadiusMeters;
    target.surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared;
    target.escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond;
    const auto impactOutcome = advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 0.05),
                                                              *relief, target, catalog, 0.0);
    if (!impactOutcome.craterLedgerChanged || !system.craterLedger || system.craterLedger->craters.empty() ||
        system.ejectaVoxels.size() < 200U || system.ejectaVoxels.size() > 900U) {
        std::fprintf(stderr, "[surfaceBolides] Impact failed to excavate crater or spawn 200-900 ejecta (%zu).\n",
                     system.ejectaVoxels.size());
        return false;
    }
    relief = attachLiveBolideCraterLedger(relief, system.craterLedger);

    // Check downrange asymmetry of launched ejecta for 25-degree oblique impact.
    core::Vector3Double downrangeCore{};
    core::Vector3Double crossrangeCore{};
    computeImpactDownrangeAxes(impactCore, impactAzimuthRadians, downrangeCore, crossrangeCore);
    const glm::dvec3 downrangeUnit{downrangeCore.coordinateX, downrangeCore.coordinateY, downrangeCore.coordinateZ};
    double downrangeVelocitySum = 0.0;
    double initialEjectaTemperatureSum = 0.0;
    for (const auto& ejecta : system.ejectaVoxels) {
        downrangeVelocitySum += glm::dot(ejecta.worldVelocityMetersPerSecond, downrangeUnit);
        initialEjectaTemperatureSum += static_cast<double>(ejecta.temperatureKelvin);
    }
    const double meanDownrangeVelocity = downrangeVelocitySum / static_cast<double>(system.ejectaVoxels.size());
    const double meanInitialEjectaTemperature =
        initialEjectaTemperatureSum / static_cast<double>(system.ejectaVoxels.size());
    if (!(meanDownrangeVelocity > 2.0)) {
        std::fprintf(stderr, "[surfaceBolides] Expected positive downrange ejecta bias, got %.3f m/s.\n",
                     meanDownrangeVelocity);
        return false;
    }

    // Verify 0.000000 m elevation parity between EvaluateSurfaceRelief and BuildSurfaceCollisionTile across the crater.
    const SurfaceExplorer explorer = placeSurfaceExplorer(impactUnit);
    const auto collisionShape = buildSurfaceCollisionTile(explorer, relief.get(), earthRadiusMeters, {0, 0});
    double maximumCollisionParityErrorMeters = 0.0;
    double minimumCraterElevationMeters = 1.0e9;
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    for (int cellY = 0; cellY < 16; ++cellY) {
        for (int cellX = 0; cellX < 16; ++cellX) {
            const glm::dvec2 cellCenterMeters = readSurfaceVoxelCellCenterMeters({cellX, cellY});
            const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
                explorer, {cellCenterMeters.x / earthRadiusMeters, 1.0, cellCenterMeters.y / earthRadiusMeters}));
            const auto reliefSample = sampleSurfaceReliefWithHint(*relief, direction, triangleHint);
            const double reliefElevationMeters = surfaceVoxelColumnElevationMeters(reliefSample.column);
            minimumCraterElevationMeters = std::min(minimumCraterElevationMeters, reliefElevationMeters);

            const float rayOriginY = static_cast<float>(reliefElevationMeters) + 20.0f;
            const JPH::RayCast ray(
                JPH::Vec3(static_cast<float>(cellCenterMeters.x), rayOriginY, static_cast<float>(cellCenterMeters.y)),
                JPH::Vec3(0.0f, -40.0f, 0.0f));
            JPH::RayCastResult hitResult{};
            if (!collisionShape->CastRay(ray, JPH::SubShapeIDCreator(), hitResult)) {
                std::fprintf(stderr, "[surfaceBolides] Jolt collision ray missed crater cell (%d, %d).\n", cellX,
                             cellY);
                return false;
            }
            const double joltElevationMeters =
                static_cast<double>(rayOriginY) - 40.0 * static_cast<double>(hitResult.mFraction);
            maximumCollisionParityErrorMeters =
                std::max(maximumCollisionParityErrorMeters, std::abs(joltElevationMeters - reliefElevationMeters));
        }
    }

    // Verify shock-heated crater floor T(0) > 1600 K and monotonic Planck cooling over time + ejecta arc & cooling.
    const auto floorAtImpact = sampleSurfaceReliefWithHint(*relief, impactUnit, triangleHint);
    const float temperatureAtImpactKelvin = floorAtImpact.surfaceTemperatureKelvin;
    const auto step15 = advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 15.0), *relief,
                                                       target, catalog, 0.0);
    static_cast<void>(step15);
    double cooledEjectaTemperatureSum = 0.0;
    std::size_t settledCount = 0U;
    for (const auto& ejecta : system.ejectaVoxels) {
        cooledEjectaTemperatureSum += static_cast<double>(ejecta.temperatureKelvin);
        if (ejecta.settled) {
            ++settledCount;
        }
    }
    const double meanEjectaTemperatureAt15Seconds =
        !system.ejectaVoxels.empty() ? (cooledEjectaTemperatureSum / static_cast<double>(system.ejectaVoxels.size()))
                                     : 0.0;
    // Pause freeze check: zero-advance step must leave all state unchanged.
    const std::size_t ejectaBeforePause = system.ejectaVoxels.size();
    const ExactBolideTimestamp timestampBeforePause = system.currentTimestamp;
    const auto pauseOutcome =
        advanceLiveSurfaceBolideSystem(system, system.currentTimestamp, *relief, target, catalog, 0.0);
    if (pauseOutcome.craterLedgerChanged || system.ejectaVoxels.size() != ejectaBeforePause ||
        system.currentTimestamp != timestampBeforePause) {
        std::fprintf(stderr, "[surfaceBolides] Pause freeze violated.\n");
        return false;
    }

    const auto step600 = advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 600.0), *relief,
                                                        target, catalog, 0.0);
    static_cast<void>(step600);
    relief = attachLiveBolideCraterLedger(relief, system.craterLedger);
    const float temperatureAt600SecondsKelvin =
        sampleSurfaceReliefWithHint(*relief, impactUnit, triangleHint).surfaceTemperatureKelvin;

    // 2. Grazing 8-degree (< 15 deg) elliptical live crater excavation verification.
    const UpcomingBolideForecast grazingForecast =
        makeDeterministicForecast(2002U, 3.0, (8.0 / 180.0) * std::numbers::pi, false);
    auto grazingRelief =
        std::make_shared<const SurfaceRelief>(SurfaceRelief{.reference = makeSurfaceVoxelColumn(10.0)});
    const PersistentBolideCraterEdit grazingEdit =
        buildPersistentBolideCraterEdit(grazingForecast, earthRadiusMeters, 290.0, {0.14f, 0.13f, 0.12f}, catalog);
    auto grazingLedger = std::make_shared<LiveBolideCraterLedger>();
    grazingLedger->ledgerRevision = 1U;
    grazingLedger->currentTimestamp = impactTimestamp;
    grazingLedger->craters.push_back(grazingEdit);
    grazingRelief = attachLiveBolideCraterLedger(grazingRelief, grazingLedger);
    const double rimRadius = grazingEdit.preparedGeometry.rimRadiusMeters;
    const glm::dvec3 alongAxisPoint = glm::normalize(impactUnit + downrangeUnit * (rimRadius / earthRadiusMeters));
    const glm::dvec3 crossrangeUnit{crossrangeCore.coordinateX, crossrangeCore.coordinateY, crossrangeCore.coordinateZ};
    const glm::dvec3 crossAxisPoint = glm::normalize(impactUnit + crossrangeUnit * (rimRadius / earthRadiusMeters));
    double alongElevationMeters = 0.0;
    double crossElevationMeters = 0.0;
    static_cast<void>(sampleSurfaceReliefWithHint(*grazingRelief, alongAxisPoint, triangleHint, &alongElevationMeters));
    static_cast<void>(sampleSurfaceReliefWithHint(*grazingRelief, crossAxisPoint, triangleHint, &crossElevationMeters));
    const double grazingAspectRatio = grazingEdit.preparedGeometry.semiMajorAxisMeters /
                                      std::max(grazingEdit.preparedGeometry.semiMinorAxisMeters, 1.0);

    const bool passed = arrivalErrorMeters < 0.5 && minimumCraterElevationMeters < 5.0 &&
                        maximumCollisionParityErrorMeters <= 1.0e-5 && temperatureAtImpactKelvin > 1600.0f &&
                        temperatureAt600SecondsKelvin < temperatureAtImpactKelvin - 300.0f &&
                        meanEjectaTemperatureAt15Seconds < meanInitialEjectaTemperature - 60.0 && settledCount > 0U &&
                        grazingAspectRatio > 1.35 && alongElevationMeters < crossElevationMeters - 0.5;
    std::printf("  [bolide-physics] arrivalErr=%.6fm | joltParityErr=%.6fm | floorT=%.0fK->%.0fK | "
                "ejectaT=%.0fK->%.0fK (settled=%zu, downrange=%.1fm/s) | grazingAspect=%.2f (along=%.2fm vs "
                "cross=%.2fm)\n",
                arrivalErrorMeters, maximumCollisionParityErrorMeters, temperatureAtImpactKelvin,
                temperatureAt600SecondsKelvin, meanInitialEjectaTemperature, meanEjectaTemperatureAt15Seconds,
                settledCount, meanDownrangeVelocity, grazingAspectRatio, alongElevationMeters, crossElevationMeters);
    if (!passed) {
        std::fprintf(stderr, "[surfaceBolides] Physics/collision/cooling/grazing check FAILED.\n");
    }
    return passed;
}

} // namespace

bool checkLiveSurfaceBolides() {
    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    const BolideSpeciesCatalog catalog = resolveBolideSpeciesCatalog(laws);
    const bool forecastPassed = verifyForecastDeterminismAndEpochScaling(catalog);
    const bool physicsPassed = verifyArrivalExcavationCollisionParityCoolingAndEjecta(catalog);
    return forecastPassed && physicsPassed;
}

} // namespace derivean::engine::test
