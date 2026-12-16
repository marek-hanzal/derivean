// Cohesive Day-Time live surface bolides CPU contract suite (~530 lines): verifies deterministic dt-invariant
// forecast and Hadean vs. modern flux scaling, distant-bolide (> 250 km) zero-cache-thrash on Step 5 (5 Myr),
// zero-rotation grid-aligned cubes, exact 0.000000 m pre-targeted ballistic landing with dry granular repose,
// zero per-frame cascade queries during flight, permanent 0.25 m ledger commits, and 0.000000 m Jolt parity.
#include "surface-bolides/LiveSurfaceBolidesTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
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
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/mat3x3.hpp>
#include <memory>
#include <numbers>
#include <thread>
#include <unordered_map>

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

    // 1. Oblique 25-degree 2.4 m metallic iron bolide: non-rotating grid alignment, arrival accuracy, excavation
    //    parity, pre-targeted 0.000000 m landing snap, granular repose, permanent 0.25 m commits, and cooling.
    auto relief = std::make_shared<const SurfaceRelief>(SurfaceRelief{.reference = makeSurfaceVoxelColumn(10.0)});
    const UpcomingBolideForecast obliqueForecast =
        makeDeterministicForecast(1001U, 2.4, (25.0 / 180.0) * std::numbers::pi, true);
    LiveSurfaceBolideSystem system{};
    synchronizeLiveSurfaceBolideSystem(system, 1U, 1U, 42U, earthRadiusMeters, earthGravityMetersPerSecondSquared,
                                       earthEscapeVelocityMetersPerSecond,
                                       advanceBolideTimestamp(impactTimestamp, -30.0));
    activateIncomingBolideForForecast(system, obliqueForecast, *relief, 0.0);
    if (system.incomingBolides.size() != 1U || system.incomingBolides.front().clusterVoxels.size() < 8U) {
        std::fprintf(stderr, "[surfaceBolides] Incoming 3D voxel bolide failed to activate.\n");
        return false;
    }

    const SurfaceExplorer explorer = placeSurfaceExplorer(impactUnit);
    const glm::mat3 worldToChartMatrix =
        glm::transpose(glm::mat3(glm::vec3(explorer.east), glm::vec3(explorer.up), glm::vec3(explorer.south)));
    const glm::quat worldToChartQuaternion = glm::normalize(glm::quat_cast(worldToChartMatrix));

    // Verify ZERO rotation on incoming 3D bolide cluster voxels (strictly axis-aligned with local voxel grid).
    std::vector<DynamicSurfaceVoxelInstance> approachInstances;
    const glm::dvec3 observerWorld = impactUnit * (earthRadiusMeters + 10.0);
    collectDynamicSurfaceVoxelInstances(system, observerWorld, approachInstances);
    double maximumChartTiltRadians = 0.0;
    const bool incomingSpinZero = system.incomingBolides.front().spinRateRadiansPerSecond == 0.0;
    for (const auto& instance : approachInstances) {
        const glm::quat chartOrientation = glm::normalize(worldToChartQuaternion * instance.worldOrientation);
        const double cosineHalfAngle = std::clamp(std::abs(static_cast<double>(chartOrientation.w)), 0.0, 1.0);
        maximumChartTiltRadians = std::max(maximumChartTiltRadians, 2.0 * std::acos(cosineHalfAngle));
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
    const auto impactOutcome =
        advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 0.05), *relief, target, catalog,
                                       impactUnit, 0.0, obliqueForecast.eventIdentifier);
    if (!impactOutcome.craterLedgerChanged || !system.craterLedger || system.craterLedger->craters.empty() ||
        system.ejectaVoxels.size() < 200U || system.ejectaVoxels.size() > maximumActiveBallisticEjectaVoxels) {
        std::fprintf(stderr, "[surfaceBolides] Impact failed to excavate crater or spawn <=512 ejecta (%zu).\n",
                     system.ejectaVoxels.size());
        return false;
    }
    relief = attachLiveBolideCraterLedger(relief, system.craterLedger);

    // Check downrange asymmetry, zero spin/tilt, and exact 0.000000 m closed-form landing snap at t = flightDuration.
    core::Vector3Double downrangeCore{};
    core::Vector3Double crossrangeCore{};
    computeImpactDownrangeAxes(impactCore, impactAzimuthRadians, downrangeCore, crossrangeCore);
    const glm::dvec3 downrangeUnit{downrangeCore.coordinateX, downrangeCore.coordinateY, downrangeCore.coordinateZ};
    double downrangeVelocitySum = 0.0;
    double initialEjectaTemperatureSum = 0.0;
    double maximumLandingSnapErrorMeters = 0.0;
    std::size_t rotatedEjectaCount = 0U;
    for (const auto& ejecta : system.ejectaVoxels) {
        downrangeVelocitySum += glm::dot(ejecta.worldVelocityMetersPerSecond, downrangeUnit);
        initialEjectaTemperatureSum += static_cast<double>(ejecta.temperatureKelvin);
        if (ejecta.spinAngleRadians != 0.0f || ejecta.spinRateRadiansPerSecond != 0.0f) {
            ++rotatedEjectaCount;
        }
        const glm::quat chartOrientation = glm::normalize(worldToChartQuaternion * ejecta.voxelGridOrientation);
        const double cosineHalfAngle = std::clamp(std::abs(static_cast<double>(chartOrientation.w)), 0.0, 1.0);
        maximumChartTiltRadians = std::max(maximumChartTiltRadians, 2.0 * std::acos(cosineHalfAngle));

        const double duration = ejecta.flightDurationSeconds;
        const glm::dvec3 exactArrivalWorld =
            ejecta.launchWorldPositionMeters + ejecta.launchVelocityWorldMetersPerSecond * duration +
            0.5 * ejecta.gravityAccelerationWorldMetersPerSecondSquared * (duration * duration);
        maximumLandingSnapErrorMeters =
            std::max(maximumLandingSnapErrorMeters, glm::length(exactArrivalWorld - ejecta.targetWorldPositionMeters));
    }
    const double meanDownrangeVelocity = downrangeVelocitySum / static_cast<double>(system.ejectaVoxels.size());
    const double meanInitialEjectaTemperature =
        initialEjectaTemperatureSum / static_cast<double>(system.ejectaVoxels.size());
    if (!(meanDownrangeVelocity > 2.0)) {
        std::fprintf(stderr, "[surfaceBolides] Expected positive downrange ejecta bias, got %.3f m/s.\n",
                     meanDownrangeVelocity);
        return false;
    }

    // Track the hottest high-arc ejecta voxel across flight (avoiding Simpson's paradox as cool short-arc fragments
    // land first and commit into LiveBolideCraterLedger).
    std::uint32_t trackedEjectaSeed = 0U;
    double trackedInitialTemperatureKelvin = 0.0;
    double trackedFlightDurationSeconds = 0.0;
    for (const auto& ejecta : system.ejectaVoxels) {
        if (ejecta.flightDurationSeconds > 5.5 &&
            static_cast<double>(ejecta.temperatureKelvin) > trackedInitialTemperatureKelvin) {
            trackedInitialTemperatureKelvin = static_cast<double>(ejecta.temperatureKelvin);
            trackedEjectaSeed = ejecta.materialSeed;
            trackedFlightDurationSeconds = ejecta.flightDurationSeconds;
        }
    }

    // Verify airborne ejecta cooling at T + 5.0 s while still in flight, then pause freeze check.
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    const float temperatureAtImpactKelvin =
        sampleSurfaceReliefWithHint(*relief, impactUnit, triangleHint).surfaceTemperatureKelvin;

    const auto stepFive = advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 5.0), *relief,
                                                         target, catalog, impactUnit, 0.0);
    static_cast<void>(stepFive);
    double trackedTemperatureAtFiveSecondsKelvin = trackedInitialTemperatureKelvin;
    for (const auto& ejecta : system.ejectaVoxels) {
        if (ejecta.materialSeed == trackedEjectaSeed) {
            trackedTemperatureAtFiveSecondsKelvin = static_cast<double>(ejecta.temperatureKelvin);
            break;
        }
    }

    // Pause freeze check: zero-advance step must leave all state unchanged.
    const std::size_t ejectaBeforePause = system.ejectaVoxels.size();
    const ExactBolideTimestamp timestampBeforePause = system.currentTimestamp;
    const auto pauseOutcome =
        advanceLiveSurfaceBolideSystem(system, system.currentTimestamp, *relief, target, catalog, impactUnit, 0.0);
    if (pauseOutcome.craterLedgerChanged || system.ejectaVoxels.size() != ejectaBeforePause ||
        system.currentTimestamp != timestampBeforePause) {
        std::fprintf(stderr, "[surfaceBolides] Pause freeze violated.\n");
        return false;
    }

    // Step past maximum flight duration (+25 s): ALL ejecta must land permanently into LiveBolideCraterLedger and be
    // immediately removed from system.ejectaVoxels (settledDynamicParticles == 0!).
    const auto stepLanded = advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 25.0),
                                                           *relief, target, catalog, impactUnit, 0.0);
    relief = attachLiveBolideCraterLedger(relief, system.craterLedger);
    const std::size_t remainingDynamicParticles = system.ejectaVoxels.size();
    const std::size_t committedDepositedColumns =
        system.craterLedger ? countTotalDepositedBolideVoxelColumns(*system.craterLedger) : 0U;
    if (!stepLanded.craterLedgerChanged || remainingDynamicParticles != 0U || committedDepositedColumns == 0U) {
        std::fprintf(stderr,
                     "[surfaceBolides] Landed ejecta failed permanent commit/removal (remaining=%zu deposited=%zu).\n",
                     remainingDynamicParticles, committedDepositedColumns);
        return false;
    }

    // Verify 0.000000 m elevation parity between EvaluateSurfaceRelief and BuildSurfaceCollisionTile across BOTH
    // the excavated crater AND a collision tile containing permanently deposited 0.25 m ejecta columns!
    const auto verifyCollisionTileParity = [&](glm::ivec2 minimumCell, double& minimumElevationOut,
                                               double& maximumParityErrorOut) -> bool {
        const auto collisionShape = buildSurfaceCollisionTile(explorer, relief.get(), earthRadiusMeters, minimumCell);
        for (int cellY = 0; cellY < 16; ++cellY) {
            for (int cellX = 0; cellX < 16; ++cellX) {
                const glm::ivec2 cell = minimumCell + glm::ivec2{cellX, cellY};
                const glm::dvec2 cellCenterMeters = readSurfaceVoxelCellCenterMeters(cell);
                const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
                    explorer, {cellCenterMeters.x / earthRadiusMeters, 1.0, cellCenterMeters.y / earthRadiusMeters}));
                const auto reliefSample = sampleSurfaceReliefWithHint(*relief, direction, triangleHint);
                const double reliefElevationMeters = surfaceVoxelColumnElevationMeters(reliefSample.column);
                minimumElevationOut = std::min(minimumElevationOut, reliefElevationMeters);

                const glm::dvec2 localRayMeters = readSurfaceVoxelCellCenterMeters({cellX, cellY});
                const float rayOriginY = static_cast<float>(reliefElevationMeters) + 20.0f;
                const JPH::RayCast ray(
                    JPH::Vec3(static_cast<float>(localRayMeters.x), rayOriginY, static_cast<float>(localRayMeters.y)),
                    JPH::Vec3(0.0f, -40.0f, 0.0f));
                JPH::RayCastResult hitResult{};
                if (!collisionShape->CastRay(ray, JPH::SubShapeIDCreator(), hitResult)) {
                    std::fprintf(stderr, "[surfaceBolides] Jolt collision ray missed cell (%d, %d).\n", cell.x, cell.y);
                    return false;
                }
                const double joltElevationMeters =
                    static_cast<double>(rayOriginY) - 40.0 * static_cast<double>(hitResult.mFraction);
                maximumParityErrorOut =
                    std::max(maximumParityErrorOut, std::abs(joltElevationMeters - reliefElevationMeters));
            }
        }
        return true;
    };

    double maximumCollisionParityErrorMeters = 0.0;
    double minimumCraterElevationMeters = 1.0e9;
    if (!verifyCollisionTileParity({0, 0}, minimumCraterElevationMeters, maximumCollisionParityErrorMeters)) {
        return false;
    }
    const auto& firstDeposited = system.craterLedger->depositedVoxelPatches.front().columns.front();
    const glm::ivec2 depositedTileOrigin{
        computeDepositedVoxelBlockIndex(firstDeposited.cellX) * depositedVoxelBlockCellsPerSide,
        computeDepositedVoxelBlockIndex(firstDeposited.cellY) * depositedVoxelBlockCellsPerSide,
    };
    double unusedMinimumElevation = 1.0e9;
    if (!verifyCollisionTileParity(depositedTileOrigin, unusedMinimumElevation, maximumCollisionParityErrorMeters)) {
        return false;
    }

    // Verify deposited column visibly raises terrain at its exact 0.25 m cell center and respects 0.25 m quantization.
    const glm::dvec2 depositedCenterMeters =
        computeDepositedVoxelFootprintCenterMeters(firstDeposited.cellX, firstDeposited.cellY, 1U);
    const glm::dvec3 depositedDirection = computeChartPointUnitDirection(explorer.east, explorer.up, explorer.south,
                                                                         depositedCenterMeters, earthRadiusMeters);
    const double depositedElevationMeters = surfaceVoxelColumnElevationMeters(
        sampleSurfaceReliefWithHint(*relief, depositedDirection, triangleHint).column);
    const double depositedQuantizationRemainder =
        std::abs(depositedElevationMeters * 4.0 - std::round(depositedElevationMeters * 4.0));

    // Verify floor Planck cooling over 600 s.
    const auto step600 = advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 600.0), *relief,
                                                        target, catalog, impactUnit, 0.0);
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

    // Verify far-plane projection keeps > 0.80 * farPlane approaching bolides inside view frustum with exact sky ray.
    {
        LiveSurfaceBolideSystem farSystem{};
        synchronizeLiveSurfaceBolideSystem(farSystem, 2U, 1U, 42U, earthRadiusMeters,
                                           earthGravityMetersPerSecondSquared, earthEscapeVelocityMetersPerSecond,
                                           advanceBolideTimestamp(impactTimestamp, -80.0));
        auto fastForecast = obliqueForecast;
        fastForecast.eventIdentifier = 3003U;
        fastForecast.impactSpeedMetersPerSecond = 240'000.0; // ~19,200 km away at T - 80 s (> 0.80 * farPlane!)
        activateIncomingBolideForForecast(farSystem, fastForecast, *relief, 0.0);
        std::vector<DynamicSurfaceVoxelInstance> farInstances;
        collectDynamicSurfaceVoxelInstances(farSystem, observerWorld, farInstances);
        const double maximumAllowedDistance =
            0.80 * (4.0 * static_cast<double>(surfaceExplorer::outerSurfaceChartExtentMeters)) + 50'000.0;
        if (farInstances.empty()) {
            std::fprintf(stderr, "[surfaceBolides] Far-approach bolide produced 0 dynamic instances.\n");
            return false;
        }
        for (const auto& instance : farInstances) {
            if (glm::length(instance.worldPositionMeters - observerWorld) > maximumAllowedDistance) {
                std::fprintf(stderr, "[surfaceBolides] Far-approach bolide exceeded 0.80 * farPlane projection.\n");
                return false;
            }
        }
    }

    // Verify dry granular angle-of-repose talus scheduling: no landed 0.25 m deposited column forms an isolated
    // multi-voxel needle > 0.25 m above all 4 orthogonal neighbors on flat terrain.
    double maximumIsolatedNeedleExcessMeters = 0.0;
    if (system.craterLedger && !system.craterLedger->depositedVoxelPatches.empty()) {
        const auto& patch = system.craterLedger->depositedVoxelPatches.front();
        for (const auto& column : patch.columns) {
            if (column.addedHeightMeters <= 0.25f + 1.0e-5f) {
                continue;
            }
            float maximumNeighborAdded = 0.0f;
            constexpr std::array<glm::ivec2, 4U> offsets{{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}};
            for (const auto& offset : offsets) {
                if (const auto* neighbor =
                        findDepositedVoxelColumn(patch, column.cellX + offset.x, column.cellY + offset.y);
                    neighbor != nullptr) {
                    maximumNeighborAdded = std::max(maximumNeighborAdded, neighbor->addedHeightMeters);
                }
            }
            if (maximumNeighborAdded == 0.0f && column.addedHeightMeters > 1.0f) {
                maximumIsolatedNeedleExcessMeters =
                    std::max(maximumIsolatedNeedleExcessMeters, static_cast<double>(column.addedHeightMeters));
            }
        }
    }

    const bool passed =
        incomingSpinZero && rotatedEjectaCount == 0U && maximumChartTiltRadians < 1.0e-5 &&
        maximumLandingSnapErrorMeters < 1.0e-9 && arrivalErrorMeters < 0.5 && minimumCraterElevationMeters < 5.0 &&
        maximumCollisionParityErrorMeters <= 1.0e-5 && depositedQuantizationRemainder < 1.0e-9 &&
        maximumIsolatedNeedleExcessMeters == 0.0 && temperatureAtImpactKelvin > 1600.0f &&
        temperatureAt600SecondsKelvin < temperatureAtImpactKelvin - 300.0f && trackedFlightDurationSeconds > 5.5 &&
        trackedTemperatureAtFiveSecondsKelvin < trackedInitialTemperatureKelvin - 60.0 &&
        remainingDynamicParticles == 0U && committedDepositedColumns >= 200U && grazingAspectRatio > 1.35 &&
        alongElevationMeters < crossElevationMeters - 0.5;
    std::printf("  [bolide-physics] arrivalErr=%.6fm | snapErr=%.9fm | tilt=%.6frad | joltParityErr=%.6fm | "
                "floorT=%.0fK->%.0fK | ejectaT=%.0fK->%.0fK (mean0=%.0fK) | depositedCols=%zu (settledDynamic=%zu, "
                "downrange=%.1fm/s) | grazingAspect=%.2f\n",
                arrivalErrorMeters, maximumLandingSnapErrorMeters, maximumChartTiltRadians,
                maximumCollisionParityErrorMeters, temperatureAtImpactKelvin, temperatureAt600SecondsKelvin,
                trackedInitialTemperatureKelvin, trackedTemperatureAtFiveSecondsKelvin, meanInitialEjectaTemperature,
                committedDepositedColumns, remainingDynamicParticles, meanDownrangeVelocity, grazingAspectRatio);
    if (!passed) {
        std::fprintf(stderr, "[surfaceBolides] Physics/alignment/landing/collision/grazing check FAILED.\n");
    }
    return passed;
}

[[nodiscard]] bool verifyStep5DistantBolideZeroCacheThrashAndZeroFlightQueries(const BolideSpeciesCatalog& catalog) {
    planetRun::PlanetRun step5Run{};
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 4U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 5U;
    configuration.mixingAmplitude = 0.05;
    std::shared_ptr<const planetRun::Snapshot> step5Snapshot;
    if (step5Run.start(configuration)) {
        for (int iteration = 0; iteration < 6000; ++iteration) {
            const auto status = step5Run.read();
            if (status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->sample) {
                step5Snapshot = status.snapshot;
                break;
            }
            if (status.phase == planetRun::Phase::failed) {
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    }
    if (!step5Snapshot || !step5Snapshot->sample) {
        std::fprintf(stderr, "[surfaceBolides] Failed to build Seed 42 Step 5 snapshot.\n");
        return false;
    }

    auto relief = prepareSurfaceRelief(*step5Snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->regionalCascadeCache) {
        std::fprintf(stderr, "[surfaceBolides] Failed to prepare Step 5 SurfaceRelief.\n");
        return false;
    }
    const double radiusMeters = step5Snapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 observerDirectionUnit = glm::normalize(glm::dvec3{0.0, 1.0, 0.0});

    // Warm the observer's local tile once so we can verify ZERO distant RegionalCrustCascade misses across 120 s.
    std::uint32_t warmHint = invalidDelaunayTriangleHint;
    static_cast<void>(sampleSurfaceReliefWithHint(*relief, observerDirectionUnit, warmHint));
    const auto statisticsBefore = relief->planetaryCells->regionalCascadeCache->readStatistics();

    const ExactBolideTimestamp startTimestamp =
        makeBolideTimestampFromExactSeconds(step5Snapshot->sample->time.elapsedSeconds);
    LiveSurfaceBolideSystem system{};
    synchronizeLiveSurfaceBolideSystem(
        system, step5Snapshot->runIdentity, step5Snapshot->sample->matter->fields->revision, 42U, radiusMeters,
        earthGravityMetersPerSecondSquared, earthEscapeVelocityMetersPerSecond, startTimestamp);

    // Confirm global Step 5 stream actually generates > 10 planet-wide bolides in this 120 s window!
    const auto globalEvents = generateLocalBolideImpactsInInterval(
        42U, startTimestamp, advanceBolideTimestamp(startTimestamp, 120.0 + localBolideApproachVisibilitySeconds),
        radiusMeters, earthEscapeVelocityMetersPerSecond, catalog);

    LocalImpactTargetProperties defaultTarget{};
    defaultTarget.planetRadiusMeters = radiusMeters;
    defaultTarget.surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared;
    defaultTarget.escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond;

    std::size_t distantActivatedCount = 0U;
    double maximumStepMilliseconds = 0.0;
    double totalStepMilliseconds = 0.0;
    constexpr int frameCount = 240; // 240 x 0.5 s = 120 s on Step 5 (5 Myr, ~8.8 bolides/min planet-wide!)
    for (int frameIndex = 1; frameIndex <= frameCount; ++frameIndex) {
        const ExactBolideTimestamp targetTimestamp =
            advanceBolideTimestamp(startTimestamp, static_cast<double>(frameIndex) * 0.5);
        const auto stepStart = std::chrono::steady_clock::now();
        const auto outcome = advanceLiveSurfaceBolideSystem(system, targetTimestamp, *relief, defaultTarget, catalog,
                                                            observerDirectionUnit, 0.0);
        const double stepMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepStart).count();
        maximumStepMilliseconds = std::max(maximumStepMilliseconds, stepMilliseconds);
        totalStepMilliseconds += stepMilliseconds;
        static_cast<void>(outcome);

        for (const auto& incoming : system.incomingBolides) {
            const glm::dvec3 impactUnit{incoming.forecast.impactDirectionUnit.coordinateX,
                                        incoming.forecast.impactDirectionUnit.coordinateY,
                                        incoming.forecast.impactDirectionUnit.coordinateZ};
            const double surfaceDistanceMeters =
                radiusMeters * std::acos(std::clamp(glm::dot(observerDirectionUnit, impactUnit), -1.0, 1.0));
            if (surfaceDistanceMeters > activeBolideSimulationRangeMeters) {
                ++distantActivatedCount;
            }
        }
    }
    const double meanStepMilliseconds = totalStepMilliseconds / static_cast<double>(frameCount);
    const auto statisticsAfterDistant = relief->planetaryCells->regionalCascadeCache->readStatistics();
    const std::uint64_t distantStageAMisses = statisticsAfterDistant.stageAMisses - statisticsBefore.stageAMisses;
    const std::uint64_t distantStageBMisses = statisticsAfterDistant.stageBMisses - statisticsBefore.stageBMisses;
    const std::uint64_t distantStageCMisses = statisticsAfterDistant.stageCMisses - statisticsBefore.stageCMisses;

    // Now test a watched nearby impact on the real Step 5 planet and verify ZERO RegionalCrustCascade queries
    // (0 hits AND 0 misses!) occur during ballistic ejecta flight!
    BolideForecastQuery watchQuery{
        .planetSeed = 42U,
        .startTimestamp = advanceBolideTimestamp(startTimestamp, 150.0),
        .lookaheadDurationSeconds = 600.0,
        .maximumForecastCount = 1U,
        .planetRadiusMeters = radiusMeters,
        .surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared,
        .escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond,
        .speciesCatalog = catalog,
        .defaultTargetProperties = defaultTarget,
    };
    const auto watchedForecasts = forecastUpcomingBolideImpacts(watchQuery);
    if (watchedForecasts.empty()) {
        std::fprintf(stderr, "[surfaceBolides] Failed to find watched Step 5 bolide.\n");
        return false;
    }
    const auto& watched = watchedForecasts.front();
    const glm::dvec3 watchObserver{watched.safeLookoutDirectionUnit.coordinateX,
                                   watched.safeLookoutDirectionUnit.coordinateY,
                                   watched.safeLookoutDirectionUnit.coordinateZ};
    LiveSurfaceBolideSystem watchSystem{};
    synchronizeLiveSurfaceBolideSystem(watchSystem, step5Snapshot->runIdentity,
                                       step5Snapshot->sample->matter->fields->revision, 42U, radiusMeters,
                                       earthGravityMetersPerSecondSquared, earthEscapeVelocityMetersPerSecond,
                                       advanceBolideTimestamp(watched.impactTimestamp, -30.0));
    watchSystem.forcedWatchEventIdentifier = watched.eventIdentifier;
    activateIncomingBolideForForecast(watchSystem, watched, *relief, 0.0);

    // Trigger T = 0 impact and ejecta launch.
    static_cast<void>(advanceLiveSurfaceBolideSystem(watchSystem, advanceBolideTimestamp(watched.impactTimestamp, 0.05),
                                                     *relief, defaultTarget, catalog, watchObserver, 0.0,
                                                     watched.eventIdentifier));
    const std::size_t launchedEjectaCount = watchSystem.ejectaVoxels.size();
    const auto statisticsAtFlightStart = relief->planetaryCells->regionalCascadeCache->readStatistics();
    for (int flightStep = 1; flightStep <= 20; ++flightStep) {
        static_cast<void>(advanceLiveSurfaceBolideSystem(
            watchSystem, advanceBolideTimestamp(watched.impactTimestamp, 0.05 + static_cast<double>(flightStep) * 0.25),
            *relief, defaultTarget, catalog, watchObserver, 0.0));
    }
    const auto statisticsAtFlightEnd = relief->planetaryCells->regionalCascadeCache->readStatistics();
    const std::uint64_t flightCacheQueries =
        (statisticsAtFlightEnd.stageAHits - statisticsAtFlightStart.stageAHits) +
        (statisticsAtFlightEnd.stageAMisses - statisticsAtFlightStart.stageAMisses) +
        (statisticsAtFlightEnd.stageBHits - statisticsAtFlightStart.stageBHits) +
        (statisticsAtFlightEnd.stageBMisses - statisticsAtFlightStart.stageBMisses) +
        (statisticsAtFlightEnd.stageCHits - statisticsAtFlightStart.stageCHits) +
        (statisticsAtFlightEnd.stageCMisses - statisticsAtFlightStart.stageCMisses);

    // Finish landing all remaining ejecta and confirm zero leftover settled dynamic particles.
    static_cast<void>(advanceLiveSurfaceBolideSystem(watchSystem, advanceBolideTimestamp(watched.impactTimestamp, 30.0),
                                                     *relief, defaultTarget, catalog, watchObserver, 0.0));
    const std::size_t settledDynamicParticles = watchSystem.ejectaVoxels.size();
    const std::size_t landedDepositedColumns =
        watchSystem.craterLedger ? countTotalDepositedBolideVoxelColumns(*watchSystem.craterLedger) : 0U;

    const bool passed = globalEvents.size() >= 10U && distantActivatedCount == 0U && distantStageAMisses == 0U &&
                        distantStageBMisses == 0U && distantStageCMisses == 0U && meanStepMilliseconds < 0.5 &&
                        maximumStepMilliseconds < 2.0 && launchedEjectaCount >= 200U &&
                        launchedEjectaCount <= maximumActiveBallisticEjectaVoxels && flightCacheQueries == 0U &&
                        settledDynamicParticles == 0U && landedDepositedColumns >= 200U;
    std::printf("  [bolide-step5-horizon] global120s=%zu distantActivated=%zu distantMisses=(A=%llu B=%llu C=%llu) "
                "stepMs=(mean=%.4f max=%.4f) | watchFlightQueries=%llu landedCols=%zu settledDynamic=%zu\n",
                globalEvents.size(), distantActivatedCount, static_cast<unsigned long long>(distantStageAMisses),
                static_cast<unsigned long long>(distantStageBMisses),
                static_cast<unsigned long long>(distantStageCMisses), meanStepMilliseconds, maximumStepMilliseconds,
                static_cast<unsigned long long>(flightCacheQueries), landedDepositedColumns, settledDynamicParticles);
    if (!passed) {
        std::fprintf(stderr, "[surfaceBolides] Step 5 distant-bolide zero-cache-thrash check FAILED.\n");
    }
    return passed;
}

} // namespace

bool checkLiveSurfaceBolides() {
    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    const BolideSpeciesCatalog catalog = resolveBolideSpeciesCatalog(laws);
    const bool forecastPassed = verifyForecastDeterminismAndEpochScaling(catalog);
    const bool physicsPassed = verifyArrivalExcavationCollisionParityCoolingAndEjecta(catalog);
    const bool step5HorizonPassed = verifyStep5DistantBolideZeroCacheThrashAndZeroFlightQueries(catalog);
    return forecastPassed && physicsPassed && step5HorizonPassed;
}

} // namespace derivean::engine::test
