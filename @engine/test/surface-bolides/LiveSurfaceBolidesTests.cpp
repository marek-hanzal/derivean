// Cohesive Day-Time live surface bolides CPU contract suite (~1,795 lines): verifies deterministic dt-invariant
// forecast and Hadean vs. modern flux scaling, distant-bolide (> 250 km) zero-cache-thrash on Step 5 (5 Myr),
// zero-rotation grid-aligned cubes, multi-scale composite-voxel ejecta with progressive Maxwell curtain delays,
// exact 0.000000 m pre-targeted ballistic landing with dry granular repose, zero per-frame cascade queries during
// flight, permanent 0.25 m ledger commits, and 0.000000 m Jolt parity.
#include "surface-bolides/LiveSurfaceBolidesTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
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

[[nodiscard]] UpcomingBolideForecast makeDeterministicBolideForecast(
    const BolideSpeciesCatalog& catalog, const ExactBolideTimestamp& impactTimestamp,
    const core::Vector3Double& impactCore, double impactAzimuthRadians, std::uint64_t eventIdentifier,
    double diameterMeters, double angleRadians, bool isIron) {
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
    const auto dimensions =
        computeVolumeConservingCraterDimensions(response.finalRimDiameterMeters, earthGravityMetersPerSecondSquared);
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
                .centerDirectionX = static_cast<float>(impactCore.coordinateX),
                .centerDirectionY = static_cast<float>(impactCore.coordinateY),
                .centerDirectionZ = static_cast<float>(impactCore.coordinateZ),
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
}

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

    // Verify ground-zero lookout placement (safeLookoutDirectionUnit == impactDirectionUnit) and dead-on incoming
    // approach ray framing through the actual SurfaceExplorer orientation + alignTerrainChart pipeline.
    const auto& firstForecast = hadeanForecastA.front();
    const double lookoutOffsetMeters =
        earthRadiusMeters * std::acos(std::clamp(core::computeDotProduct(firstForecast.impactDirectionUnit,
                                                                         firstForecast.safeLookoutDirectionUnit),
                                                 -1.0, 1.0));
    core::Vector3Double forecastDownrange{};
    core::Vector3Double forecastCrossrange{};
    computeImpactDownrangeAxes(firstForecast.impactDirectionUnit, firstForecast.impactAzimuthRadians, forecastDownrange,
                               forecastCrossrange);
    const double expectedClampedPitchRadians =
        std::clamp(firstForecast.impactAngleRadians, 0.0, 89.0 * std::numbers::pi / 180.0);
    const glm::dvec3 expectedIncomingRayWorld = glm::normalize(
        glm::dvec3{-forecastDownrange.coordinateX, -forecastDownrange.coordinateY, -forecastDownrange.coordinateZ} *
            std::cos(expectedClampedPitchRadians) +
        glm::dvec3{firstForecast.impactDirectionUnit.coordinateX, firstForecast.impactDirectionUnit.coordinateY,
                   firstForecast.impactDirectionUnit.coordinateZ} *
            std::sin(expectedClampedPitchRadians));
    SurfaceExplorer lookoutExplorer = placeSurfaceExplorer({firstForecast.safeLookoutDirectionUnit.coordinateX,
                                                            firstForecast.safeLookoutDirectionUnit.coordinateY,
                                                            firstForecast.safeLookoutDirectionUnit.coordinateZ});
    lookoutExplorer.yawRadians = firstForecast.recommendedLookoutYawRadians;
    lookoutExplorer.pitchRadians = firstForecast.recommendedLookoutPitchRadians;
    const SurfaceRelief flatLookoutRelief{.reference = makeSurfaceVoxelColumn(0.0)};
    alignTerrainChart(lookoutExplorer, earthRadiusMeters);
    settleSurfaceLanding(lookoutExplorer, earthRadiusMeters, flatLookoutRelief);
    const SurfaceExplorerView lookoutView =
        readSurfaceExplorerView(lookoutExplorer, earthRadiusMeters, &flatLookoutRelief);
    const glm::dvec3 actualViewRayWorld = glm::normalize(surfaceDirectionToWorld(lookoutExplorer, lookoutView.look));
    const double approachRayAlignmentDot = glm::dot(actualViewRayWorld, expectedIncomingRayWorld);

    // Verify all 5 solar-system meteorite classes appear deterministically with distinct matte albedos and labels.
    std::array<std::size_t, 5U> meteoriteClassCounts{};
    for (std::uint64_t sampleIdentifier = 1U; sampleIdentifier <= 250U; ++sampleIdentifier) {
        const bool metallicSample = (sampleIdentifier % 4U) == 0U;
        const BolideMeteoriteClass classified = classifyBolideMeteorite(sampleIdentifier, metallicSample);
        const BolideMeteoriteProfile profile = describeBolideMeteoriteProfile(classified);
        if (profile.shortLabel == nullptr || profile.displayName == nullptr || profile.matteAlbedoRgb.x <= 0.0f ||
            profile.matteAlbedoRgb.y <= 0.0f || profile.matteAlbedoRgb.z <= 0.0f) {
            std::fprintf(stderr, "[surfaceBolides] Invalid meteorite profile metadata.\n");
            return false;
        }
        ++meteoriteClassCounts[static_cast<std::size_t>(classified)];
    }
    const bool allMeteoriteClassesRepresented =
        std::ranges::all_of(meteoriteClassCounts, [](std::size_t count) noexcept {
            return count > 0U;
        });

    if (!(hadeanLeadSeconds > 0.0 && hadeanLeadSeconds < 600.0 && modernExpectedPerDay > 0.2 &&
          modernExpectedPerDay < 2.0 && hadeanExpectedPerMinute > 1.0 && lookoutOffsetMeters < 1.0e-6 &&
          approachRayAlignmentDot > 0.999999 && allMeteoriteClassesRepresented &&
          std::isfinite(firstForecast.recommendedLookoutYawRadians) &&
          std::isfinite(firstForecast.recommendedLookoutPitchRadians))) {
        std::fprintf(stderr,
                     "[surfaceBolides] Epoch scaling or ground-zero lookout failed: hadeanLead=%.2fs modernLead=%.2fh "
                     "modernPerDay=%.3f lookoutOffset=%.9fm rayDot=%.9f classesOk=%d\n",
                     hadeanLeadSeconds, modernLeadHours, modernExpectedPerDay, lookoutOffsetMeters,
                     approachRayAlignmentDot, allMeteoriteClassesRepresented ? 1 : 0);
        return false;
    }
    std::printf("  [bolide-forecast] 5Myr lead=%.1fs (%.1f/min) | 4.568Gyr lead=%.1fh (%.2f/day) | "
                "groundZeroOffset=%.9fm rayDot=%.9f | classes=(%zu,%zu,%zu,%zu,%zu)\n",
                hadeanLeadSeconds, hadeanExpectedPerMinute, modernLeadHours, modernExpectedPerDay, lookoutOffsetMeters,
                approachRayAlignmentDot, meteoriteClassCounts[0], meteoriteClassCounts[1], meteoriteClassCounts[2],
                meteoriteClassCounts[3], meteoriteClassCounts[4]);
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
        return makeDeterministicBolideForecast(catalog, impactTimestamp, impactCore, impactAzimuthRadians,
                                               eventIdentifier, diameterMeters, angleRadians, isIron);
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

    // Verify ZERO rotation on incoming 3D bolide cluster AND wake voxels, plus wake alignment & monotonic cooling.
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

    const std::size_t headClusterVoxelCount = system.incomingBolides.front().clusterVoxels.size();
    const std::size_t wakeVoxelCount =
        approachInstances.size() >= headClusterVoxelCount ? (approachInstances.size() - headClusterVoxelCount) : 0U;
    const glm::dvec3 bolideHeadWorldPosition = system.incomingBolides.front().currentWorldPositionMeters;
    const glm::dvec3 reverseVelocityDirectionUnit =
        -glm::normalize(system.incomingBolides.front().impactVelocityWorldMetersPerSecond);
    bool wakeMonotonicCooling = wakeVoxelCount >= 20U;
    bool wakeMonotonicDistance = wakeVoxelCount >= 20U;
    bool wakeMonotonicEdgeTaper = wakeVoxelCount >= 20U;
    double minimumWakeAlignmentDot = 1.0;
    double previousWakeProjectionMeters = 0.0;
    float previousWakeTemperatureKelvin = 1.0e9f;
    float previousWakeEdgeMeters = 1.0e9f;
    for (std::size_t wakeIndex = 0U; wakeIndex < wakeVoxelCount; ++wakeIndex) {
        const auto& wakeInstance = approachInstances[headClusterVoxelCount + wakeIndex];
        const glm::dvec3 offsetFromHead = wakeInstance.worldPositionMeters - bolideHeadWorldPosition;
        const double offsetLength = glm::length(offsetFromHead);
        const double projectionAlongTrail = glm::dot(offsetFromHead, reverseVelocityDirectionUnit);
        if (offsetLength > 1.0e-6) {
            minimumWakeAlignmentDot = std::min(minimumWakeAlignmentDot,
                                               glm::dot(offsetFromHead / offsetLength, reverseVelocityDirectionUnit));
        } else {
            minimumWakeAlignmentDot = -1.0;
        }
        if (!(projectionAlongTrail > previousWakeProjectionMeters)) {
            wakeMonotonicDistance = false;
        }
        if (!(wakeInstance.temperatureKelvin < previousWakeTemperatureKelvin)) {
            wakeMonotonicCooling = false;
        }
        if (!(wakeInstance.voxelEdgeMeters < previousWakeEdgeMeters)) {
            wakeMonotonicEdgeTaper = false;
        }
        previousWakeProjectionMeters = projectionAlongTrail;
        previousWakeTemperatureKelvin = wakeInstance.temperatureKelvin;
        previousWakeEdgeMeters = wakeInstance.voxelEdgeMeters;
    }
    const float wakeHeadTemperatureKelvin =
        wakeVoxelCount > 0U ? approachInstances[headClusterVoxelCount].temperatureKelvin : 0.0f;
    const float wakeTailTemperatureKelvin = wakeVoxelCount > 0U ? approachInstances.back().temperatureKelvin : 0.0f;

    // Verify atmosphericPressureScale > 0 lengthens and heats the glowing wake relative to vacuum.
    bool atmosphereBoostsWake = false;
    {
        LiveSurfaceBolideSystem atmosphericSystem = system;
        atmosphericSystem.incomingBolides.front().atmosphericPressureScale = 1.0;
        std::vector<DynamicSurfaceVoxelInstance> atmosphericInstances;
        collectDynamicSurfaceVoxelInstances(atmosphericSystem, observerWorld, atmosphericInstances);
        if (atmosphericInstances.size() == approachInstances.size() && wakeVoxelCount > 0U) {
            const double vacuumTailLength = glm::dot(
                approachInstances.back().worldPositionMeters - bolideHeadWorldPosition, reverseVelocityDirectionUnit);
            const double atmosphericTailLength =
                glm::dot(atmosphericInstances.back().worldPositionMeters - bolideHeadWorldPosition,
                         reverseVelocityDirectionUnit);
            const float atmosphericHeadKelvin = atmosphericInstances[headClusterVoxelCount].temperatureKelvin;
            atmosphereBoostsWake =
                atmosphericTailLength > vacuumTailLength * 1.3 && atmosphericHeadKelvin > wakeHeadTemperatureKelvin;
        }
    }

    // Verify strictly monotonic non-decreasing visual angular diameter across 600 km -> 50 m (zero sub-pixel vanish
    // dip at 10 km!) and zero ground clipping of wake voxels right at T = 0.
    bool angularDiameterMonotonic = true;
    double angularDiameterAtSixHundredKilometersRadians = 0.0;
    double angularDiameterAtTenKilometersRadians = 0.0;
    double angularDiameterAtFiftyMetersRadians = 0.0;
    bool wakeClearsGroundAtImpact = true;
    {
        constexpr std::array<double, 8U> approachDistancesMeters{600'000.0, 200'000.0, 60'000.0, 20'000.0,
                                                                 10'000.0,  2'000.0,   400.0,    50.0};
        LiveSurfaceBolideSystem probeSystem = system;
        double previousAngularDiameterRadians = 0.0;
        for (const double distanceMeters : approachDistancesMeters) {
            auto& probeBolide = probeSystem.incomingBolides.front();
            probeBolide.currentWorldPositionMeters = observerWorld + reverseVelocityDirectionUnit * distanceMeters;
            const double leadSeconds = distanceMeters / probeBolide.forecast.impactSpeedMetersPerSecond;
            probeSystem.currentTimestamp = advanceBolideTimestamp(impactTimestamp, -leadSeconds);
            std::vector<DynamicSurfaceVoxelInstance> probeInstances;
            collectDynamicSurfaceVoxelInstances(probeSystem, observerWorld, probeInstances);
            if (probeInstances.size() < headClusterVoxelCount) {
                angularDiameterMonotonic = false;
                break;
            }
            double maximumClusterRadiusMeters = 0.0;
            for (std::size_t clusterIndex = 0U; clusterIndex < headClusterVoxelCount; ++clusterIndex) {
                const auto& instance = probeInstances[clusterIndex];
                const double centerOffset =
                    glm::length(instance.worldPositionMeters - probeBolide.currentWorldPositionMeters);
                maximumClusterRadiusMeters = std::max(
                    maximumClusterRadiusMeters, centerOffset + 0.5 * static_cast<double>(instance.voxelEdgeMeters));
            }
            const double angularDiameterRadians = (2.0 * maximumClusterRadiusMeters) / distanceMeters;
            if (angularDiameterRadians + 1.0e-9 < previousAngularDiameterRadians) {
                angularDiameterMonotonic = false;
            }
            previousAngularDiameterRadians = angularDiameterRadians;
            if (distanceMeters == 600'000.0) {
                angularDiameterAtSixHundredKilometersRadians = angularDiameterRadians;
            } else if (distanceMeters == 10'000.0) {
                angularDiameterAtTenKilometersRadians = angularDiameterRadians;
            } else if (distanceMeters == 50.0) {
                angularDiameterAtFiftyMetersRadians = angularDiameterRadians;
            }
        }
        // Check T = 0 ground clearance for every wake voxel.
        probeSystem.incomingBolides.front().currentWorldPositionMeters =
            probeSystem.incomingBolides.front().impactGroundWorldPositionMeters;
        probeSystem.currentTimestamp = impactTimestamp;
        std::vector<DynamicSurfaceVoxelInstance> impactTimeInstances;
        collectDynamicSurfaceVoxelInstances(probeSystem, observerWorld, impactTimeInstances);
        for (std::size_t wakeIndex = headClusterVoxelCount; wakeIndex < impactTimeInstances.size(); ++wakeIndex) {
            const auto& wakeInstance = impactTimeInstances[wakeIndex];
            const double clearanceMeters = glm::dot(
                wakeInstance.worldPositionMeters - probeSystem.incomingBolides.front().impactGroundWorldPositionMeters,
                impactUnit);
            if (clearanceMeters < 0.5 * static_cast<double>(wakeInstance.voxelEdgeMeters) - 1.0e-4) {
                wakeClearsGroundAtImpact = false;
            }
        }
    }

    const glm::dvec3 positionAtTZero = evaluateIncomingBolideWorldPositionMeters(
        system.incomingBolides.front(), impactTimestamp, earthGravityMetersPerSecondSquared);
    const double arrivalErrorMeters =
        glm::length(positionAtTZero - system.incomingBolides.front().impactGroundWorldPositionMeters);
    if (!(arrivalErrorMeters < 0.5)) {
        std::fprintf(stderr, "[surfaceBolides] Arrival error too large: %.6f m\n", arrivalErrorMeters);
        return false;
    }

    // Place a grounded SurfaceExplorer right at ground zero BEFORE crater excavation so we verify
    // reconcileSurfaceSupport drops the player cleanly onto the excavated crater floor at T = 0.
    const auto preImpactRelief = relief;
    SurfaceExplorer groundZeroExplorer = placeSurfaceExplorer(impactUnit);
    settleSurfaceLanding(groundZeroExplorer, earthRadiusMeters, *preImpactRelief);
    const double preImpactGroundZeroElevationMeters =
        readSurfaceExplorerGroundElevationMeters(groundZeroExplorer, earthRadiusMeters, preImpactRelief.get());

    LocalImpactTargetProperties target{};
    target.planetRadiusMeters = earthRadiusMeters;
    target.surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared;
    target.escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond;
    const auto impactOutcome =
        advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 0.05), *relief, target, catalog,
                                       impactUnit, 0.0, obliqueForecast.eventIdentifier);
    if (!impactOutcome.craterLedgerChanged || !system.craterLedger || system.craterLedger->craters.empty() ||
        impactOutcome.newlyImpactedEvents.size() != 1U || system.ejectaVoxels.size() < 200U ||
        system.ejectaVoxels.size() > maximumActiveBallisticEjectaVoxels) {
        std::fprintf(stderr, "[surfaceBolides] Impact failed to excavate crater or spawn <=%zu ejecta (%zu).\n",
                     maximumActiveBallisticEjectaVoxels, system.ejectaVoxels.size());
        return false;
    }
    const auto& excavatedCrater = system.craterLedger->craters.front();
    const double earlyExcavationProgress =
        evaluateBolideCraterExcavationProgress(excavatedCrater, advanceBolideTimestamp(impactTimestamp, 0.05));
    const double midExcavationProgress = evaluateBolideCraterExcavationProgress(
        excavatedCrater, advanceBolideTimestamp(impactTimestamp, 0.55 * excavatedCrater.excavationDurationSeconds));
    const double fullExcavationProgress = evaluateBolideCraterExcavationProgress(
        excavatedCrater, advanceBolideTimestamp(impactTimestamp, excavatedCrater.excavationDurationSeconds + 0.05));
    const bool maxwellExcavationRampValid =
        excavatedCrater.excavationDurationSeconds >= craterExcavationMinimumDurationSeconds &&
        excavatedCrater.excavationDurationSeconds <= craterExcavationMaximumDurationSeconds &&
        earlyExcavationProgress > 0.0 && earlyExcavationProgress < midExcavationProgress &&
        midExcavationProgress < fullExcavationProgress && std::abs(fullExcavationProgress - 1.0) < 1.0e-12;
    relief = attachLiveBolideCraterLedger(relief, system.craterLedger);

    reconcileSurfaceSupport(groundZeroExplorer, earthRadiusMeters, *preImpactRelief, *relief);
    const double postImpactGroundZeroElevationMeters =
        readSurfaceExplorerGroundElevationMeters(groundZeroExplorer, earthRadiusMeters, relief.get());
    const bool groundZeroSupportReconciled =
        !groundZeroExplorer.flying && groundZeroExplorer.altitudeMeters == 0.0 &&
        std::isfinite(groundZeroExplorer.chartMeters.x) && std::isfinite(groundZeroExplorer.chartMeters.y) &&
        std::isfinite(postImpactGroundZeroElevationMeters) &&
        postImpactGroundZeroElevationMeters < preImpactGroundZeroElevationMeters - 2.5;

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

    // Verify deposited column visibly raises terrain at its exact 0.25 m cell center, respects 0.25 m quantization,
    // AND produces ZERO corner-tilt / ZERO single-vertex spike when sampled through continuous heightfield mode
    // (includeDepositedBolideVoxels = false) while discrete cell + Jolt sampling still see full boulder height!
    const glm::dvec2 depositedCenterMeters =
        computeDepositedVoxelFootprintCenterMeters(firstDeposited.cellX, firstDeposited.cellY, 1U);
    const glm::dvec3 depositedDirection = computeChartPointUnitDirection(explorer.east, explorer.up, explorer.south,
                                                                         depositedCenterMeters, earthRadiusMeters);
    const auto discreteBoulderSample = sampleSurfaceReliefDualStageWithHint(
        *relief, depositedDirection, triangleHint, PlanetaryCascadeEvaluationMode::StageCOnly, false, nullptr, true);
    const auto continuousBoulderSample = sampleSurfaceReliefDualStageWithHint(
        *relief, depositedDirection, triangleHint, PlanetaryCascadeEvaluationMode::StageCOnly, false, nullptr, false);
    const double depositedElevationMeters = surfaceVoxelColumnElevationMeters(discreteBoulderSample.primary.column);
    const double depositedQuantizationRemainder =
        std::abs(depositedElevationMeters * 4.0 - std::round(depositedElevationMeters * 4.0));
    const double discreteVsContinuousBoulderDeltaMeters =
        discreteBoulderSample.primaryElevationMeters - continuousBoulderSample.primaryElevationMeters;

    // Sample all 4 cell corners in continuous mode (matching BakePlanetarySurfaceChunk continuousGrid corners):
    // verify exact 0.000000 m deposited-boulder leak against a crater-only ledger even on sloped rim boulders, AND
    // confirm < 0.08 m corner spread on an outer-blanket deposited boulder on flat terrain.
    auto craterOnlyLedger = std::make_shared<LiveBolideCraterLedger>(*system.craterLedger);
    craterOnlyLedger->depositedVoxelPatches.clear();
    const auto craterOnlyRelief = attachLiveBolideCraterLedger(preImpactRelief, craterOnlyLedger);
    const auto visitCellCornerDirections = [&](std::int32_t cellX, std::int32_t cellY, auto&& visitor) {
        for (int cornerOffsetY = 0; cornerOffsetY <= 1; ++cornerOffsetY) {
            for (int cornerOffsetX = 0; cornerOffsetX <= 1; ++cornerOffsetX) {
                const glm::dvec2 cornerChartMeters{
                    static_cast<double>(cellX + cornerOffsetX) * depositedVoxelCellSizeMeters,
                    static_cast<double>(cellY + cornerOffsetY) * depositedVoxelCellSizeMeters,
                };
                visitor(computeChartPointUnitDirection(explorer.east, explorer.up, explorer.south, cornerChartMeters,
                                                       earthRadiusMeters));
            }
        }
    };
    double maximumCornerDepositedLeakMeters = 0.0;
    visitCellCornerDirections(firstDeposited.cellX, firstDeposited.cellY, [&](const glm::dvec3& cornerDirection) {
        const auto cornerSample = sampleSurfaceReliefDualStageWithHint(
            *relief, cornerDirection, triangleHint, PlanetaryCascadeEvaluationMode::StageCOnly, false, nullptr, false);
        const auto craterOnlyCornerSample =
            sampleSurfaceReliefDualStageWithHint(*craterOnlyRelief, cornerDirection, triangleHint,
                                                 PlanetaryCascadeEvaluationMode::StageCOnly, false, nullptr, false);
        maximumCornerDepositedLeakMeters =
            std::max(maximumCornerDepositedLeakMeters,
                     std::abs(cornerSample.primaryElevationMeters - craterOnlyCornerSample.primaryElevationMeters));
    });

    const DepositedBolideVoxelColumn* outerBlanketColumn = &firstDeposited;
    const double minimumFlatBlanketRadiusMeters = 2.0 * static_cast<double>(excavatedCrater.crater.rimRadiusMeters);
    for (const auto& candidateColumn : system.craterLedger->depositedVoxelPatches.front().columns) {
        const glm::dvec2 candidateCenterMeters =
            computeDepositedVoxelFootprintCenterMeters(candidateColumn.cellX, candidateColumn.cellY, 1U);
        if (std::hypot(candidateCenterMeters.x, candidateCenterMeters.y) >= minimumFlatBlanketRadiusMeters) {
            outerBlanketColumn = &candidateColumn;
            break;
        }
    }
    double minimumCornerContinuousElevationMeters = 1.0e9;
    double maximumCornerContinuousElevationMeters = -1.0e9;
    visitCellCornerDirections(
        outerBlanketColumn->cellX, outerBlanketColumn->cellY, [&](const glm::dvec3& cornerDirection) {
            const auto cornerSample =
                sampleSurfaceReliefDualStageWithHint(*relief, cornerDirection, triangleHint,
                                                     PlanetaryCascadeEvaluationMode::StageCOnly, false, nullptr, false);
            minimumCornerContinuousElevationMeters =
                std::min(minimumCornerContinuousElevationMeters, cornerSample.primaryElevationMeters);
            maximumCornerContinuousElevationMeters =
                std::max(maximumCornerContinuousElevationMeters, cornerSample.primaryElevationMeters);
        });
    const double continuousCornerSpreadMeters =
        maximumCornerContinuousElevationMeters - minimumCornerContinuousElevationMeters;
    const bool continuousHeightfieldExcludesBoulderSpikes =
        std::abs(discreteVsContinuousBoulderDeltaMeters - static_cast<double>(firstDeposited.addedHeightMeters)) <
            1.0e-5 &&
        maximumCornerDepositedLeakMeters < 1.0e-9 && continuousCornerSpreadMeters < 0.08;

    // Verify meteorite-class contrasting albedo diversity on projectile-derived ejecta (~20-35% of fragments).
    bool meteoriteEjectaContrastVerified = false;
    {
        auto chondriteForecast = makeDeterministicForecast(4004U, 2.6, (35.0 / 180.0) * std::numbers::pi, false);
        chondriteForecast.meteoriteClass = BolideMeteoriteClass::OrdinaryChondrite;
        const BolideMeteoriteProfile chondriteProfile =
            describeBolideMeteoriteProfile(BolideMeteoriteClass::OrdinaryChondrite);
        std::vector<ActiveBallisticEjectaVoxel> chondriteEjecta;
        const glm::vec3 darkBasaltCrustAlbedo{0.10f, 0.095f, 0.09f};
        spawnBallisticEjectaVoxels(42U, chondriteForecast, impactTimestamp, impactUnit * (earthRadiusMeters + 10.0),
                                   earthRadiusMeters, earthGravityMetersPerSecondSquared, 290.0, darkBasaltCrustAlbedo,
                                   catalog, *preImpactRelief, chondriteEjecta);
        std::size_t contrastingProjectileCount = 0U;
        for (const auto& fragment : chondriteEjecta) {
            if (glm::length(fragment.matteAlbedoRgb - chondriteProfile.matteAlbedoRgb) < 0.08f) {
                ++contrastingProjectileCount;
            }
        }
        const double projectileFraction = chondriteEjecta.empty() ? 0.0
                                                                  : static_cast<double>(contrastingProjectileCount) /
                                                                        static_cast<double>(chondriteEjecta.size());
        meteoriteEjectaContrastVerified = projectileFraction >= 0.18 && projectileFraction <= 0.40;
    }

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
    grazingLedger->currentTimestamp =
        advanceBolideTimestamp(impactTimestamp, grazingEdit.excavationDurationSeconds + 0.1);
    static_cast<void>(grazingLedger->craters.append(grazingEdit));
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
        incomingSpinZero && rotatedEjectaCount == 0U && maximumChartTiltRadians < 1.0e-5 && wakeVoxelCount >= 20U &&
        maxwellExcavationRampValid && wakeMonotonicCooling && wakeMonotonicDistance && wakeMonotonicEdgeTaper &&
        minimumWakeAlignmentDot > 0.98 && wakeHeadTemperatureKelvin >= 2'400.0f && wakeTailTemperatureKelvin < 950.0f &&
        atmosphereBoostsWake && angularDiameterMonotonic &&
        angularDiameterAtTenKilometersRadians > angularDiameterAtSixHundredKilometersRadians &&
        angularDiameterAtFiftyMetersRadians > angularDiameterAtTenKilometersRadians && wakeClearsGroundAtImpact &&
        groundZeroSupportReconciled && continuousHeightfieldExcludesBoulderSpikes && meteoriteEjectaContrastVerified &&
        maximumLandingSnapErrorMeters < 1.0e-9 && arrivalErrorMeters < 0.5 && minimumCraterElevationMeters < 5.0 &&
        maximumCollisionParityErrorMeters <= 1.0e-5 && depositedQuantizationRemainder < 1.0e-9 &&
        maximumIsolatedNeedleExcessMeters == 0.0 && temperatureAtImpactKelvin > 1600.0f &&
        temperatureAt600SecondsKelvin < temperatureAtImpactKelvin - 300.0f && trackedFlightDurationSeconds > 5.5 &&
        trackedTemperatureAtFiveSecondsKelvin < trackedInitialTemperatureKelvin - 60.0 &&
        remainingDynamicParticles == 0U && committedDepositedColumns >= 200U && grazingAspectRatio > 1.35 &&
        alongElevationMeters < crossElevationMeters - 0.5;
    std::printf(
        "  [bolide-physics] arrivalErr=%.6fm | snapErr=%.9fm | tilt=%.6frad | wake=%zu (%.0fK->%.0fK "
        "alignDot=%.4f atmBoost=%d) | angDiam=(600km:%.4f 10km:%.4f 50m:%.4f) | groundZeroReconcile=%.2fm->%.2fm | "
        "contCornerSpread=%.4fm | joltParityErr=%.6fm | floorT=%.0fK->%.0fK | ejectaT=%.0fK->%.0fK "
        "(mean0=%.0fK) | depositedCols=%zu (settledDynamic=%zu, downrange=%.1fm/s) | grazingAspect=%.2f\n",
        arrivalErrorMeters, maximumLandingSnapErrorMeters, maximumChartTiltRadians, wakeVoxelCount,
        wakeHeadTemperatureKelvin, wakeTailTemperatureKelvin, minimumWakeAlignmentDot, atmosphereBoostsWake ? 1 : 0,
        angularDiameterAtSixHundredKilometersRadians, angularDiameterAtTenKilometersRadians,
        angularDiameterAtFiftyMetersRadians, preImpactGroundZeroElevationMeters, postImpactGroundZeroElevationMeters,
        continuousCornerSpreadMeters, maximumCollisionParityErrorMeters, temperatureAtImpactKelvin,
        temperatureAt600SecondsKelvin, trackedInitialTemperatureKelvin, trackedTemperatureAtFiveSecondsKelvin,
        meanInitialEjectaTemperature, committedDepositedColumns, remainingDynamicParticles, meanDownrangeVelocity,
        grazingAspectRatio);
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

bool verifyBallisticGravityExactRadiativeCoolingAndEjectaConservation(const BolideSpeciesCatalog& catalog) {
    // 1. P0-1: Incoming live bolide accelerates strictly DOWNWARD (a . n < 0) under 2-body central gravity.
    const double planetRadiusMeters = 6.371e6;
    const glm::dvec3 normalUnit{0.0, 1.0, 0.0};
    const ExactBolideTimestamp impactTime{1000, 0.0};
    ActiveIncomingBolide testBolide{};
    testBolide.forecast.impactTimestamp = impactTime;
    testBolide.forecast.impactDirectionUnit = {normalUnit.x, normalUnit.y, normalUnit.z};
    testBolide.impactGroundWorldPositionMeters = normalUnit * planetRadiusMeters;
    testBolide.impactVelocityWorldMetersPerSecond = glm::dvec3{12'000.0, -14'000.0, 0.0};

    const glm::dvec3 positionBefore = evaluateIncomingBolideWorldPositionMeters(
        testBolide, advanceBolideTimestamp(impactTime, -31.0), earthGravityMetersPerSecondSquared);
    const glm::dvec3 positionMid = evaluateIncomingBolideWorldPositionMeters(
        testBolide, advanceBolideTimestamp(impactTime, -30.0), earthGravityMetersPerSecondSquared);
    const glm::dvec3 positionAfter = evaluateIncomingBolideWorldPositionMeters(
        testBolide, advanceBolideTimestamp(impactTime, -29.0), earthGravityMetersPerSecondSquared);
    const glm::dvec3 positionAtImpact =
        evaluateIncomingBolideWorldPositionMeters(testBolide, impactTime, earthGravityMetersPerSecondSquared);
    const glm::dvec3 finiteDifferenceAcceleration = positionAfter - 2.0 * positionMid + positionBefore;
    const double radialAcceleration = glm::dot(finiteDifferenceAcceleration, glm::normalize(positionMid));
    const double radiusMid = glm::length(positionMid);
    const double expectedRadialAcceleration =
        -earthGravityMetersPerSecondSquared * (planetRadiusMeters * planetRadiusMeters) / (radiusMid * radiusMid);
    const double impactLandingErrorMeters = glm::length(positionAtImpact - testBolide.impactGroundWorldPositionMeters);

    // 2. P0-2: Exact T^4 - T_amb^4 radiative cooling matches 4000-step RK4 reference to < 1e-6 at 1500 K / 1000 K.
    constexpr double initialKelvin = 1500.0;
    constexpr double ambientKelvin = 1000.0;
    constexpr double coolingCoefficient = 1.0e-11;
    const auto integrateReferenceRk4 = [](double startKelvin, double ambient, double rate,
                                          double durationSeconds) noexcept -> double {
        constexpr int stepCount = 4000;
        const double stepSeconds = durationSeconds / static_cast<double>(stepCount);
        const auto derivative = [ambient, rate](double temperature) noexcept {
            const double t2 = temperature * temperature;
            const double a2 = ambient * ambient;
            return -rate * (t2 * t2 - a2 * a2);
        };
        double temperature = startKelvin;
        for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
            const double k1 = derivative(temperature);
            const double k2 = derivative(temperature + 0.5 * stepSeconds * k1);
            const double k3 = derivative(temperature + 0.5 * stepSeconds * k2);
            const double k4 = derivative(temperature + stepSeconds * k3);
            temperature += (stepSeconds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        }
        return temperature;
    };
    double maximumCoolingRelativeError = 0.0;
    for (const double sampleSeconds : {5.0, 25.0, 100.0}) {
        const double analyticKelvin =
            evaluateRadiativelyCooledTemperatureKelvin(initialKelvin, ambientKelvin, coolingCoefficient, sampleSeconds);
        const double rk4Kelvin = integrateReferenceRk4(initialKelvin, ambientKelvin, coolingCoefficient, sampleSeconds);
        maximumCoolingRelativeError =
            std::max(maximumCoolingRelativeError, std::abs(analyticKelvin - rk4Kelvin) / rk4Kelvin);
    }

    // 3. P0-5: Small 0.5 m bolide conserves total volume (bowl + scaled analytical rim + discrete ejecta == V_proj).
    const double smallDiameterMeters = 0.5;
    const double projectileVolume =
        (std::numbers::pi / 6.0) * smallDiameterMeters * smallDiameterMeters * smallDiameterMeters;
    const double projectileMass = catalog.silicateChondriticDensityKilogramsPerCubicMeter * projectileVolume;
    const PhysicalBolideImpactEvent smallEvent{
        .impactTimeSeconds = 1000.0,
        .impactDirectionUnit = {0.0, 1.0, 0.0},
        .projectileMassKilograms = projectileMass,
        .projectileDensityKilogramsPerCubicMeter = catalog.silicateChondriticDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = catalog.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = 17'000.0,
        .impactAngleRadians = 0.25 * std::numbers::pi,
        .impactAzimuthRadians = 0.0,
        .kineticEnergyJoules = 0.5 * projectileMass * 17'000.0 * 17'000.0,
    };
    const LocalImpactTargetProperties solidTarget{
        .surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared,
        .escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond,
        .planetRadiusMeters = planetRadiusMeters,
        .surfaceSkinTemperatureKelvin = 290.0,
        .structuralSolidusTemperatureKelvin = 1320.0,
        .structuralLiquidusTemperatureKelvin = 1520.0,
    };
    const auto response = computeBolideImpactResponse(smallEvent, solidTarget);
    const auto dimensions =
        computeVolumeConservingCraterDimensions(response.finalRimDiameterMeters, earthGravityMetersPerSecondSquared);
    UpcomingBolideForecast smallForecast{};
    smallForecast.eventIdentifier = 777U;
    smallForecast.impactTimestamp = impactTime;
    smallForecast.impactTimeSeconds = impactTime.approximateTotalSeconds();
    smallForecast.impactDirectionUnit = smallEvent.impactDirectionUnit;
    smallForecast.projectileDiameterMeters = smallDiameterMeters;
    smallForecast.projectileMassKilograms = projectileMass;
    smallForecast.projectileDensityKilogramsPerCubicMeter = smallEvent.projectileDensityKilogramsPerCubicMeter;
    smallForecast.projectileSpeciesKey = smallEvent.projectileSpeciesKey;
    smallForecast.impactSpeedMetersPerSecond = smallEvent.impactSpeedMetersPerSecond;
    smallForecast.impactAngleRadians = smallEvent.impactAngleRadians;
    smallForecast.kineticEnergyJoules = smallEvent.kineticEnergyJoules;
    smallForecast.hitsSolidCrust = true;
    smallForecast.predictedPeakShockFloorTemperatureKelvin = 1950.0;
    smallForecast.predictedCrater = ImpactCraterRecord{
        .centerDirectionX = 0.0f,
        .centerDirectionY = 1.0f,
        .centerDirectionZ = 0.0f,
        .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
        .complexityBlend = static_cast<float>(dimensions.complexityBlend),
        .impactAngleRadians = static_cast<float>(smallEvent.impactAngleRadians),
        .impactAzimuthRadians = 0.0f,
    };

    const SurfaceRelief flatRelief{.reference = makeSurfaceVoxelColumn(0.0)};
    LiveSurfaceBolideSystem smallSystem{};
    synchronizeLiveSurfaceBolideSystem(smallSystem, 1U, 1U, 12345U, planetRadiusMeters,
                                       earthGravityMetersPerSecondSquared, earthEscapeVelocityMetersPerSecond,
                                       advanceBolideTimestamp(impactTime, -5.0));
    activateIncomingBolideForForecast(smallSystem, smallForecast, flatRelief, 0.0);
    const auto impactOutcome = advanceLiveSurfaceBolideSystem(smallSystem, advanceBolideTimestamp(impactTime, 0.05),
                                                              flatRelief, solidTarget, catalog, normalUnit, 0.0);
    double discreteEjectaVolume = 0.0;
    const double cellArea = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
    for (const auto& ejecta : smallSystem.ejectaVoxels) {
        const std::uint8_t span = std::clamp<std::uint8_t>(ejecta.targetSpanCells, 1U, 4U);
        for (std::size_t slot = 0U; slot < static_cast<std::size_t>(span) * span; ++slot) {
            discreteEjectaVolume += static_cast<double>(ejecta.targetCellAddedHeightMeters[slot]) * cellArea;
        }
    }
    const double analyticalRimVolume =
        !impactOutcome.newlyImpactedCraters.empty()
            ? computeCraterPositiveRimVolumeCubicMeters(impactOutcome.newlyImpactedCraters.front().crater)
            : 0.0;
    const double rimScale = !impactOutcome.newlyImpactedCraters.empty()
                                ? impactOutcome.newlyImpactedCraters.front().analyticalEjectaVolumeScale
                                : 1.0;
    const double netAddedVolume = -analyticalRimVolume + rimScale * analyticalRimVolume + discreteEjectaVolume;
    const double relativeVolumeError = std::abs(netAddedVolume - projectileVolume) / std::max(analyticalRimVolume, 1.0);

    const bool passed = radialAcceleration < -8.0 && std::abs(radialAcceleration - expectedRadialAcceleration) < 0.05 &&
                        impactLandingErrorMeters < 1.0e-9 && maximumCoolingRelativeError < 1.0e-6 &&
                        !impactOutcome.newlyImpactedCraters.empty() && relativeVolumeError < 1.0e-3;
    std::printf("  [bolide-p0-contracts] radialAccel=%.4f (expected=%.4f) m/s^2 coolRk4Err=%.2e "
                "ejectaVol=%.3f rimScale=%.4f netVol=%.4f (proj=%.4f) relErr=%.2e\n",
                radialAcceleration, expectedRadialAcceleration, maximumCoolingRelativeError, discreteEjectaVolume,
                rimScale, netAddedVolume, projectileVolume, relativeVolumeError);
    if (!passed) {
        std::fprintf(stderr, "[surfaceBolides] P0-1/P0-2/P0-5 contract verification FAILED.\n");
    }
    return passed;
}

bool verifyUnboundedBolideHistoryAndCausalLinks(const BolideSpeciesCatalog& catalog) {
    using namespace simulation::history;

    constexpr double planetRadiusMeters = 6.371e6;
    constexpr double earthGravityMetersPerSecondSquared = 9.81;
    constexpr double earthEscapeVelocityMetersPerSecond = 11'186.0;
    constexpr std::uint64_t targetCraterCount = 310U;
    constexpr std::uint64_t targetDepositedPatchCount = 90U;

    const LocalImpactTargetProperties solidTarget{
        .surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared,
        .escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond,
        .planetRadiusMeters = planetRadiusMeters,
        .surfaceSkinTemperatureKelvin = 290.0,
    };
    const SurfaceRelief flatRelief{.reference = makeSurfaceVoxelColumn(0.0)};
    CausalHistoryLedger historyLedger{};
    LiveSurfaceBolideSystem system{};
    system.historyLedger = &historyLedger;
    const ExactBolideTimestamp startTimestamp{10'000, 0.0};
    synchronizeLiveSurfaceBolideSystem(system, 11U, 1U, 999U, planetRadiusMeters, earthGravityMetersPerSecondSquared,
                                       earthEscapeVelocityMetersPerSecond, startTimestamp);

    // 1. Impact > 300 persistent craters without truncation and preserve BolideEntry -> CraterFormation causal links.
    for (std::uint64_t craterIndex = 0U; craterIndex < targetCraterCount; ++craterIndex) {
        const double angleRadians = 0.0002 * static_cast<double>(craterIndex);
        const glm::dvec3 impactUnit = glm::normalize(glm::dvec3{std::cos(angleRadians), std::sin(angleRadians), 0.0});
        const ExactBolideTimestamp impactTime =
            advanceBolideTimestamp(startTimestamp, 2.0 * static_cast<double>(craterIndex + 1U));
        UpcomingBolideForecast forecast{
            .eventIdentifier = 500'000U + craterIndex,
            .impactTimestamp = impactTime,
            .impactDirectionUnit = {impactUnit.x, impactUnit.y, impactUnit.z},
            .projectileDiameterMeters = 1.6,
            .projectileMassKilograms = 6'500.0,
            .projectileDensityKilogramsPerCubicMeter = 3'100.0,
            .impactSpeedMetersPerSecond = 17'000.0,
            .impactAngleRadians = 0.78,
            .impactAzimuthRadians = 0.25,
            .kineticEnergyJoules = 9.3925e11,
            .predictedCrater =
                ImpactCraterRecord{
                    .centerDirectionX = static_cast<float>(impactUnit.x),
                    .centerDirectionY = static_cast<float>(impactUnit.y),
                    .centerDirectionZ = static_cast<float>(impactUnit.z),
                    .rimRadiusMeters = 12.0f,
                    .excavationDepthMeters = 4.2f,
                    .rimHeightMeters = 1.1f,
                    .impactAngleRadians = 0.78f,
                    .impactAzimuthRadians = 0.25f,
                },
            .predictedPeakShockFloorTemperatureKelvin = 1'950.0,
            .hitsSolidCrust = true,
        };
        activateIncomingBolideForForecast(system, forecast, flatRelief, 0.0);
        static_cast<void>(advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTime, 0.05), flatRelief,
                                                         solidTarget, catalog, impactUnit, 0.0,
                                                         forecast.eventIdentifier, &historyLedger));
    }

    // 2. Commit > 80 distinct deposited ejecta chart patches without truncation and verify EjectaDeposition links.
    if (!system.craterLedger || system.craterLedger->craters.empty()) {
        return false;
    }
    auto mutableLedger = std::make_shared<LiveBolideCraterLedger>(*system.craterLedger);
    const std::uint64_t sampleCraterHistoryIdentifier = mutableLedger->craters.front().historyEventIdentifier;
    for (std::uint64_t patchIndex = 0U; patchIndex < targetDepositedPatchCount; ++patchIndex) {
        const double longitudeRadians = 0.04 * static_cast<double>(patchIndex);
        const double latitudeRadians = 0.02 * static_cast<double>(patchIndex % 17U) - 0.16;
        const glm::dvec3 patchDirection =
            glm::normalize(glm::dvec3{std::cos(latitudeRadians) * std::cos(longitudeRadians), std::sin(latitudeRadians),
                                      std::cos(latitudeRadians) * std::sin(longitudeRadians)});
        const auto chartAnchor = resolvePlanetFixedVoxelGridAnchor(patchDirection, planetRadiusMeters);
        ActiveBallisticEjectaVoxel landedVoxel{
            .launchTimestamp = startTimestamp,
            .chartUpUnit = chartAnchor.up,
            .chartEastUnit = chartAnchor.east,
            .chartSouthUnit = chartAnchor.south,
            .flightDurationSeconds = 1.0,
            .targetBaseCellX = static_cast<std::int32_t>(patchIndex),
            .targetBaseCellY = 0,
            .targetSpanCells = 1U,
            .targetCellAddedHeightMeters = {0.25f},
            .causeHistoryEventIdentifier = sampleCraterHistoryIdentifier,
        };
        commitLandedBallisticEjectaIntoLedger(*mutableLedger, landedVoxel, planetRadiusMeters, &historyLedger,
                                              system.sourceRunIdentity);
    }
    system.craterLedger = std::move(mutableLedger);

    const bool cratersRetained =
        system.craterLedger->craters.size() == targetCraterCount && system.craterLedger->craters.pageCount() >= 3U;
    const bool patchesRetained = system.craterLedger->depositedVoxelPatches.size() >= targetDepositedPatchCount &&
                                 system.craterLedger->depositedVoxelPatches.pageCount() >= 2U;
    const auto& firstCrater = system.craterLedger->craters.front();
    const auto& lastCrater = system.craterLedger->craters.back();
    const auto firstAncestors = historyLedger.collectCausalAncestors(firstCrater.historyEventIdentifier);
    const auto lastAncestors = historyLedger.collectCausalAncestors(lastCrater.historyEventIdentifier);
    const auto firstBolideDescendants = historyLedger.collectCausalDescendants(firstCrater.causeEventIdentifier);
    const bool hasDepositionDescendant =
        std::ranges::any_of(firstBolideDescendants, [](const HistoryEventRecord& record) noexcept {
            return record.eventKind == HistoryEventKind::EjectaDeposition;
        });
    const bool causalLinksIntact =
        firstCrater.historyEventIdentifier != invalidHistoryEventIdentifier &&
        firstCrater.causeEventIdentifier != invalidHistoryEventIdentifier &&
        lastCrater.historyEventIdentifier != invalidHistoryEventIdentifier && firstAncestors.size() == 1U &&
        firstAncestors[0U].eventKind == HistoryEventKind::BolideEntry && lastAncestors.size() == 1U &&
        lastAncestors[0U].eventKind == HistoryEventKind::BolideEntry && hasDepositionDescendant;

    std::printf("  [4G-6j-b bolide-history] craters=%zu(pages=%zu) patches=%zu(pages=%zu) causalOk=%d\n",
                system.craterLedger->craters.size(), system.craterLedger->craters.pageCount(),
                system.craterLedger->depositedVoxelPatches.size(),
                system.craterLedger->depositedVoxelPatches.pageCount(), causalLinksIntact ? 1 : 0);
    return cratersRetained && patchesRetained && causalLinksIntact;
}

[[nodiscard]] bool verifyMultiScaleCompositeCurtainEjecta(const BolideSpeciesCatalog& catalog) {
    const glm::dvec3 impactUnit{0.0, 0.0, 1.0};
    const core::Vector3Double impactCore{0.0, 0.0, 1.0};
    const ExactBolideTimestamp impactTimestamp{250'000LL, 0.0};
    UpcomingBolideForecast mediumForecast = makeDeterministicBolideForecast(
        catalog, impactTimestamp, impactCore, 0.35, 9009U, 2.6, (48.0 / 180.0) * std::numbers::pi, false);
    mediumForecast.meteoriteClass = BolideMeteoriteClass::OrdinaryChondrite;

    const SurfaceRelief flatRelief{.reference = makeSurfaceVoxelColumn(10.0)};
    LocalImpactTargetProperties target{};
    target.planetRadiusMeters = earthRadiusMeters;
    target.surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared;
    target.escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond;
    target.surfaceSkinTemperatureKelvin = 290.0;

    LiveSurfaceBolideSystem system{};
    synchronizeLiveSurfaceBolideSystem(system, 77U, 1U, 42U, earthRadiusMeters, earthGravityMetersPerSecondSquared,
                                       earthEscapeVelocityMetersPerSecond,
                                       advanceBolideTimestamp(impactTimestamp, -5.0));
    activateIncomingBolideForForecast(system, mediumForecast, flatRelief, 0.0);
    static_cast<void>(advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 0.05), flatRelief,
                                                     target, catalog, impactUnit, 0.0, mediumForecast.eventIdentifier));

    // 1. Rich count & multi-scale diversity (0.25 m, 0.50 m, 0.75 m, 1.00 m all present on a medium bolide impact).
    std::size_t quarterMeterCount = 0U;
    std::size_t halfMeterCount = 0U;
    std::size_t threeQuarterMeterCount = 0U;
    std::size_t oneMeterCount = 0U;
    double minimumLaunchDelaySeconds = 1.0e9;
    double maximumLaunchDelaySeconds = -1.0;
    double minimumLaunchSpeedMetersPerSecond = 1.0e9;
    double maximumLaunchSpeedMetersPerSecond = 0.0;
    double maximumApexHeightMeters = 0.0;
    double apexHeightSumMeters = 0.0;
    double maximumLandingSnapErrorMeters = 0.0;
    double fineSpallSpeedSum = 0.0;
    std::size_t fineSpallCount = 0U;
    double largeBoulderSpeedSum = 0.0;
    std::size_t largeBoulderCount = 0U;
    std::size_t launchedEarlyCount = 0U;
    std::size_t delayedEarlyCount = 0U;
    std::vector<double> launchSpeedsMetersPerSecond;
    launchSpeedsMetersPerSecond.reserve(system.ejectaVoxels.size());

    for (const auto& ejecta : system.ejectaVoxels) {
        const int span = static_cast<int>(std::lround(static_cast<double>(ejecta.voxelEdgeMeters) * 4.0));
        if (span == 1) {
            ++quarterMeterCount;
        } else if (span == 2) {
            ++halfMeterCount;
        } else if (span == 3) {
            ++threeQuarterMeterCount;
        } else if (span >= 4) {
            ++oneMeterCount;
        }
        minimumLaunchDelaySeconds = std::min(minimumLaunchDelaySeconds, ejecta.launchDelaySeconds);
        maximumLaunchDelaySeconds = std::max(maximumLaunchDelaySeconds, ejecta.launchDelaySeconds);
        if (ejecta.ageSeconds >= 0.0) {
            ++launchedEarlyCount;
        } else {
            ++delayedEarlyCount;
        }

        const double launchSpeed = glm::length(ejecta.launchVelocityWorldMetersPerSecond);
        launchSpeedsMetersPerSecond.push_back(launchSpeed);
        minimumLaunchSpeedMetersPerSecond = std::min(minimumLaunchSpeedMetersPerSecond, launchSpeed);
        maximumLaunchSpeedMetersPerSecond = std::max(maximumLaunchSpeedMetersPerSecond, launchSpeed);

        const double verticalSpeed = glm::dot(ejecta.launchVelocityWorldMetersPerSecond, ejecta.chartUpUnit);
        const double apexHeightMeters =
            verticalSpeed > 0.0 ? ((verticalSpeed * verticalSpeed) / (2.0 * earthGravityMetersPerSecondSquared)) : 0.0;
        maximumApexHeightMeters = std::max(maximumApexHeightMeters, apexHeightMeters);
        apexHeightSumMeters += apexHeightMeters;

        if (span == 1) {
            fineSpallSpeedSum += launchSpeed;
            ++fineSpallCount;
        } else if (span >= 3) {
            largeBoulderSpeedSum += launchSpeed;
            ++largeBoulderCount;
        }

        const double duration = ejecta.flightDurationSeconds;
        const glm::dvec3 exactArrivalWorld =
            ejecta.launchWorldPositionMeters + ejecta.launchVelocityWorldMetersPerSecond * duration +
            0.5 * ejecta.gravityAccelerationWorldMetersPerSecondSquared * (duration * duration);
        maximumLandingSnapErrorMeters =
            std::max(maximumLandingSnapErrorMeters, glm::length(exactArrivalWorld - ejecta.targetWorldPositionMeters));
    }

    // Stratigraphic thermal gradient: early inner shocked core much hotter than late shallow outer rim.
    double coreTemperatureSumKelvin = 0.0;
    std::size_t coreSampleCount = 0U;
    double outerRimTemperatureSumKelvin = 0.0;
    std::size_t outerRimSampleCount = 0U;
    std::size_t nearCapSpeedCount = 0U;
    for (std::size_t index = 0U; index < system.ejectaVoxels.size(); ++index) {
        const auto& ejecta = system.ejectaVoxels[index];
        if (launchSpeedsMetersPerSecond[index] >= maximumLaunchSpeedMetersPerSecond - 0.25) {
            ++nearCapSpeedCount;
        }
        if (ejecta.launchDelaySeconds < 0.25 * maximumLaunchDelaySeconds) {
            coreTemperatureSumKelvin += static_cast<double>(ejecta.initialTemperatureKelvin);
            ++coreSampleCount;
        } else if (ejecta.launchDelaySeconds > 0.75 * maximumLaunchDelaySeconds) {
            outerRimTemperatureSumKelvin += static_cast<double>(ejecta.initialTemperatureKelvin);
            ++outerRimSampleCount;
        }
    }
    const double meanCoreTemperatureKelvin =
        coreSampleCount > 0U ? (coreTemperatureSumKelvin / static_cast<double>(coreSampleCount)) : 0.0;
    const double meanOuterRimTemperatureKelvin =
        outerRimSampleCount > 0U ? (outerRimTemperatureSumKelvin / static_cast<double>(outerRimSampleCount)) : 0.0;
    const double meanApexHeightMeters =
        system.ejectaVoxels.empty() ? 0.0 : (apexHeightSumMeters / static_cast<double>(system.ejectaVoxels.size()));
    const double meanFineSpallSpeedMetersPerSecond =
        fineSpallCount > 0U ? (fineSpallSpeedSum / static_cast<double>(fineSpallCount)) : 0.0;
    const double meanLargeBoulderSpeedMetersPerSecond =
        largeBoulderCount > 0U ? (largeBoulderSpeedSum / static_cast<double>(largeBoulderCount)) : 0.0;
    const double nearCapSpeedFraction =
        system.ejectaVoxels.empty()
            ? 1.0
            : (static_cast<double>(nearCapSpeedCount) / static_cast<double>(system.ejectaVoxels.size()));

    // 2. Verify delayed fragments are strictly hidden before launch and appear progressively across curtain eruption.
    const glm::dvec3 observerWorld = impactUnit * (earthRadiusMeters + 10.0);
    bool hiddenBeforeLaunchVerified = false;
    bool compositeChildDetailVerified = false;
    for (const auto& candidateBoulder : system.ejectaVoxels) {
        if (candidateBoulder.voxelEdgeMeters >= 0.75f && candidateBoulder.launchDelaySeconds > 0.25) {
            LiveSurfaceBolideSystem probeSystem{};
            probeSystem.initialized = true;
            probeSystem.currentTimestamp = advanceBolideTimestamp(impactTimestamp, 0.05);
            probeSystem.ejectaVoxels.push_back(candidateBoulder);

            std::vector<DynamicSurfaceVoxelInstance> beforeLaunchInstances;
            collectDynamicSurfaceVoxelInstances(probeSystem, observerWorld, beforeLaunchInstances);
            hiddenBeforeLaunchVerified = beforeLaunchInstances.empty();

            probeSystem.currentTimestamp = advanceBolideTimestamp(candidateBoulder.launchTimestamp, 0.15);
            probeSystem.ejectaVoxels.front().ageSeconds = 0.15;
            std::vector<DynamicSurfaceVoxelInstance> afterLaunchInstances;
            std::vector<DynamicSurfaceVoxelInstance> replayInstances;
            collectDynamicSurfaceVoxelInstances(probeSystem, observerWorld, afterLaunchInstances);
            collectDynamicSurfaceVoxelInstances(probeSystem, observerWorld, replayInstances);

            double minimumPairwiseOffsetMeters = 1.0e9;
            float maximumAlbedoDifference = 0.0f;
            bool exactReplayMatches = afterLaunchInstances.size() == replayInstances.size();
            for (std::size_t firstIndex = 0U; firstIndex < afterLaunchInstances.size(); ++firstIndex) {
                if (exactReplayMatches) {
                    exactReplayMatches &=
                        afterLaunchInstances[firstIndex].worldPositionMeters ==
                            replayInstances[firstIndex].worldPositionMeters &&
                        afterLaunchInstances[firstIndex].matteAlbedoRgb == replayInstances[firstIndex].matteAlbedoRgb &&
                        afterLaunchInstances[firstIndex].materialSeed == replayInstances[firstIndex].materialSeed;
                }
                for (std::size_t secondIndex = firstIndex + 1U; secondIndex < afterLaunchInstances.size();
                     ++secondIndex) {
                    const double offsetMeters = glm::length(afterLaunchInstances[firstIndex].worldPositionMeters -
                                                            afterLaunchInstances[secondIndex].worldPositionMeters);
                    minimumPairwiseOffsetMeters = std::min(minimumPairwiseOffsetMeters, offsetMeters);
                    const float albedoDifference = glm::length(afterLaunchInstances[firstIndex].matteAlbedoRgb -
                                                               afterLaunchInstances[secondIndex].matteAlbedoRgb);
                    maximumAlbedoDifference = std::max(maximumAlbedoDifference, albedoDifference);
                }
            }
            compositeChildDetailVerified = exactReplayMatches && afterLaunchInstances.size() >= 2U &&
                                           afterLaunchInstances.size() <= 6U && minimumPairwiseOffsetMeters >= 0.24 &&
                                           maximumAlbedoDifference > 0.005f;
            break;
        }
    }

    // 3. Advance through curtain eruption: T + 0.55 s -> T + 1.55 s and verify composite instance amplification.
    static_cast<void>(advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 0.55), flatRelief,
                                                     target, catalog, impactUnit, 0.0));
    std::size_t launchedMidCount = 0U;
    for (const auto& ejecta : system.ejectaVoxels) {
        if (ejecta.ageSeconds >= 0.0) {
            ++launchedMidCount;
        }
    }

    static_cast<void>(advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 1.55), flatRelief,
                                                     target, catalog, impactUnit, 0.0));
    std::size_t activeLateEjectaCount = 0U;
    for (const auto& ejecta : system.ejectaVoxels) {
        if (!ejecta.settled && !ejecta.pendingLiquidAbsorption && ejecta.ageSeconds >= 0.0) {
            ++activeLateEjectaCount;
        }
    }
    std::vector<DynamicSurfaceVoxelInstance> curtainInstances;
    collectDynamicSurfaceVoxelInstances(system, observerWorld, curtainInstances);
    const bool compositeInstancesExceedEjectaCount =
        activeLateEjectaCount > 0U && curtainInstances.size() > activeLateEjectaCount;

    static_cast<void>(advanceLiveSurfaceBolideSystem(system, advanceBolideTimestamp(impactTimestamp, 25.0), flatRelief,
                                                     target, catalog, impactUnit, 0.0));
    const bool allSettledCleanly = system.ejectaVoxels.empty();

    const bool multiScalePresent =
        quarterMeterCount > 0U && halfMeterCount > 0U && threeQuarterMeterCount > 0U && oneMeterCount > 0U;
    const bool curtainProgressionValid =
        minimumLaunchDelaySeconds >= 0.0 && maximumLaunchDelaySeconds > minimumLaunchDelaySeconds + 0.35 &&
        maximumLaunchDelaySeconds <= 1.50 && delayedEarlyCount > 0U && launchedMidCount > launchedEarlyCount &&
        activeLateEjectaCount > launchedMidCount && hiddenBeforeLaunchVerified;
    const bool trajectoriesValid = maximumApexHeightMeters > 20.0 && meanApexHeightMeters > 4.0 &&
                                   (maximumLaunchSpeedMetersPerSecond - minimumLaunchSpeedMetersPerSecond) > 15.0 &&
                                   nearCapSpeedFraction < 0.15 &&
                                   meanFineSpallSpeedMetersPerSecond > meanLargeBoulderSpeedMetersPerSecond &&
                                   maximumLandingSnapErrorMeters < 1.0e-9;
    const bool stratigraphyValid = meanCoreTemperatureKelvin > 1'500.0 && meanOuterRimTemperatureKelvin < 700.0;

    const bool passed = multiScalePresent && curtainProgressionValid && compositeChildDetailVerified &&
                        compositeInstancesExceedEjectaCount && trajectoriesValid && stratigraphyValid &&
                        allSettledCleanly;
    std::printf("  [4G-6p bolide-curtain] scales=(0.25:%zu 0.50:%zu 0.75:%zu 1.00:%zu) delay=[%.3f,%.3f]s "
                "curtain=(%zu->%zu->%zu) instances=%zu/%zu speed=[%.1f,%.1f]m/s(nearCap=%.2f fine=%.1f boulder=%.1f) "
                "apex=(mean=%.1fm max=%.1fm) stratT=(core=%.0fK rim=%.0fK) snapErr=%.2e\n",
                quarterMeterCount, halfMeterCount, threeQuarterMeterCount, oneMeterCount, minimumLaunchDelaySeconds,
                maximumLaunchDelaySeconds, launchedEarlyCount, launchedMidCount, activeLateEjectaCount,
                curtainInstances.size(), activeLateEjectaCount, minimumLaunchSpeedMetersPerSecond,
                maximumLaunchSpeedMetersPerSecond, nearCapSpeedFraction, meanFineSpallSpeedMetersPerSecond,
                meanLargeBoulderSpeedMetersPerSecond, meanApexHeightMeters, maximumApexHeightMeters,
                meanCoreTemperatureKelvin, meanOuterRimTemperatureKelvin, maximumLandingSnapErrorMeters);
    if (!passed) {
        std::fprintf(stderr,
                     "[surfaceBolides] 4G-6p multi-scale/composite/curtain check FAILED "
                     "(scales=%d curtain=%d child=%d instAmp=%d traj=%d strat=%d settled=%d).\n",
                     multiScalePresent ? 1 : 0, curtainProgressionValid ? 1 : 0, compositeChildDetailVerified ? 1 : 0,
                     compositeInstancesExceedEjectaCount ? 1 : 0, trajectoriesValid ? 1 : 0, stratigraphyValid ? 1 : 0,
                     allSettledCleanly ? 1 : 0);
    }
    return passed;
}

[[nodiscard]] bool verifyBolideHistoryAtomicFailureAndSubSecondPrecision(const BolideSpeciesCatalog& catalog) {
    using namespace simulation::history;

    const glm::dvec3 impactUnit{1.0, 0.0, 0.0};
    const SurfaceRelief flatRelief{.reference = makeSurfaceVoxelColumn(0.0)};
    const LocalImpactTargetProperties solidTarget{
        .surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared,
        .escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond,
        .planetRadiusMeters = earthRadiusMeters,
        .surfaceSkinTemperatureKelvin = 290.0,
    };

    const auto makeTestForecast = [&](std::uint64_t eventIdentifier, double fractionalSeconds) {
        return UpcomingBolideForecast{
            .eventIdentifier = eventIdentifier,
            .impactTimestamp = ExactBolideTimestamp{5'000, fractionalSeconds},
            .impactDirectionUnit = {impactUnit.x, impactUnit.y, impactUnit.z},
            .projectileDiameterMeters = 1.6,
            .projectileMassKilograms = 6'500.0,
            .projectileDensityKilogramsPerCubicMeter = 3'100.0,
            .impactSpeedMetersPerSecond = 17'000.0,
            .impactAngleRadians = 0.78,
            .impactAzimuthRadians = 0.25,
            .kineticEnergyJoules = 9.3925e11,
            .predictedCrater =
                ImpactCraterRecord{
                    .centerDirectionX = static_cast<float>(impactUnit.x),
                    .centerDirectionY = static_cast<float>(impactUnit.y),
                    .centerDirectionZ = static_cast<float>(impactUnit.z),
                    .rimRadiusMeters = 14.0f,
                    .excavationDepthMeters = 4.5f,
                    .rimHeightMeters = 1.2f,
                    .impactAngleRadians = 0.78f,
                    .impactAzimuthRadians = 0.25f,
                },
            .predictedPeakShockFloorTemperatureKelvin = 1'950.0,
            .hitsSolidCrust = true,
        };
    };

    const auto runWithLedgerCap = [&](std::size_t ledgerCapacity, bool capCraterPayloadChannel) {
        CausalHistoryLedger boundedLedger(ledgerCapacity);
        LiveSurfaceBolideSystem system{};
        system.historyLedger = &boundedLedger;
        synchronizeLiveSurfaceBolideSystem(system, 33U, 1U, 123U, earthRadiusMeters, earthGravityMetersPerSecondSquared,
                                           earthEscapeVelocityMetersPerSecond, ExactBolideTimestamp{5'000, 0.0});
        if (capCraterPayloadChannel) {
            auto cappedCraterLedger = std::make_shared<LiveBolideCraterLedger>();
            cappedCraterLedger->craters = BolideCraterHistoryChannel(0U);
            system.craterLedger = std::move(cappedCraterLedger);
        }
        const auto forecast = makeTestForecast(610'001U, 0.25);
        activateIncomingBolideForForecast(system, forecast, flatRelief, 0.0);
        const auto outcome =
            advanceLiveSurfaceBolideSystem(system, ExactBolideTimestamp{5'000, 0.50}, flatRelief, solidTarget, catalog,
                                           impactUnit, 0.0, forecast.eventIdentifier, &boundedLedger);
        const bool emptyCraters = !system.craterLedger || system.craterLedger->craters.empty();
        return outcome.mandatoryWriteFailed && !outcome.historyCommitError.empty() &&
               boundedLedger.totalEventCount() == 0U && boundedLedger.nextEventIdentifier() == 1U && emptyCraters;
    };

    const bool parentFailRolledBack = runWithLedgerCap(0U, false);
    const bool childFailRolledBack = runWithLedgerCap(1U, false);
    const bool payloadFailRolledBack = runWithLedgerCap(64U, true);

    // Two impacts within the same integer second preserve exact fractional spacing, unified diameter/depth, and tile
    // key.
    CausalHistoryLedger fullLedger;
    LiveSurfaceBolideSystem subSecondSystem{};
    subSecondSystem.historyLedger = &fullLedger;
    synchronizeLiveSurfaceBolideSystem(subSecondSystem, 34U, 1U, 124U, earthRadiusMeters,
                                       earthGravityMetersPerSecondSquared, earthEscapeVelocityMetersPerSecond,
                                       ExactBolideTimestamp{5'000, 0.0});
    const auto earlyForecast = makeTestForecast(610'101U, 0.125);
    const auto lateForecast = makeTestForecast(610'102U, 0.625);
    activateIncomingBolideForForecast(subSecondSystem, earlyForecast, flatRelief, 0.0);
    activateIncomingBolideForForecast(subSecondSystem, lateForecast, flatRelief, 0.0);
    const auto subSecondOutcome =
        advanceLiveSurfaceBolideSystem(subSecondSystem, ExactBolideTimestamp{5'000, 0.90}, flatRelief, solidTarget,
                                       catalog, impactUnit, 0.0, earlyForecast.eventIdentifier, &fullLedger);
    const auto* bolideOne = fullLedger.findEventByIdentifier(1U);
    const auto* craterOne = fullLedger.findEventByIdentifier(2U);
    const auto* bolideTwo = fullLedger.findEventByIdentifier(3U);
    const bool subSecondAndUnifiedPassed =
        !subSecondOutcome.mandatoryWriteFailed && bolideOne != nullptr && craterOne != nullptr &&
        bolideTwo != nullptr && bolideOne->eventKind == HistoryEventKind::BolideEntry &&
        craterOne->eventKind == HistoryEventKind::CraterFormation &&
        bolideTwo->eventKind == HistoryEventKind::BolideEntry &&
        bolideOne->position.exactTimeSeconds == simulation::time::ExactSeconds::fromNormalized(5'000, 1U, 8U) &&
        bolideTwo->position.exactTimeSeconds == simulation::time::ExactSeconds::fromNormalized(5'000, 5U, 8U) &&
        bolideOne->position.exactTimeSeconds < bolideTwo->position.exactTimeSeconds &&
        (bolideTwo->position.exactTimeSeconds - bolideOne->position.exactTimeSeconds) ==
            simulation::time::ExactSeconds{1U, 2U} &&
        std::abs(craterOne->primaryQuantity - 28.0) < 1.0e-4 && std::abs(craterOne->secondaryQuantity - 4.5) < 1.0e-4 &&
        craterOne->carrier.carrierKind == CarrierKind::SurfaceTile && craterOne->carrier.hasSurfaceTileKey();

    std::printf("  [4G-6o bolide-h09] parentRollback=%d childRollback=%d payloadRollback=%d subSecondUnified=%d\n",
                parentFailRolledBack ? 1 : 0, childFailRolledBack ? 1 : 0, payloadFailRolledBack ? 1 : 0,
                subSecondAndUnifiedPassed ? 1 : 0);
    return parentFailRolledBack && childFailRolledBack && payloadFailRolledBack && subSecondAndUnifiedPassed;
}

[[nodiscard]] bool verifyBolideEjectaVolumeParityAndCapPruning(const BolideSpeciesCatalog& catalog) {
    using namespace simulation::history;

    const glm::dvec3 impactUnit{0.0, 0.0, 1.0};
    const core::Vector3Double impactCore{0.0, 0.0, 1.0};
    const ExactBolideTimestamp impactTimestamp{10'000, 0.0};
    const double inclinationRadians = (48.0 / 180.0) * std::numbers::pi;
    const SurfaceRelief dryRelief{.reference = makeSurfaceVoxelColumn(10.0)};
    const LocalImpactTargetProperties solidTarget{
        .surfaceGravityMetersPerSecondSquared = earthGravityMetersPerSecondSquared,
        .escapeVelocityMetersPerSecond = earthEscapeVelocityMetersPerSecond,
        .planetRadiusMeters = earthRadiusMeters,
        .surfaceSkinTemperatureKelvin = 290.0,
    };

    // Build a flat +/-2 km liquid pool snapshot covering every ballistic ejecta landing footprint.
    auto liquidPoolSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    liquidPoolSnapshot->centerDirectionUnit = impactUnit;
    liquidPoolSnapshot->eastAxisUnit = {1.0, 0.0, 0.0};
    liquidPoolSnapshot->southAxisUnit = {0.0, -1.0, 0.0};
    liquidPoolSnapshot->planetRadiusMeters = earthRadiusMeters;
    liquidPoolSnapshot->minimumNormalDot = 0.99;
    liquidPoolSnapshot->gridSideCells = 4U;
    liquidPoolSnapshot->cellSpacingMeters = 1'000.0;
    liquidPoolSnapshot->halfExtentMeters = 2'000.0;
    liquidPoolSnapshot->hasActiveMobileFlow = true;
    liquidPoolSnapshot->ambientOnly = false;
    liquidPoolSnapshot->surfaceElevationMeters.assign(16U, 10.0);
    liquidPoolSnapshot->temperatureKelvin.assign(16U, 1'600.0f);
    liquidPoolSnapshot->matteAlbedoRgb.assign(16U, glm::vec3{0.1f, 0.1f, 0.1f});
    liquidPoolSnapshot->mobileDepthMeters.assign(16U, 2.0f);
    SurfaceRelief wetRelief = dryRelief;
    wetRelief.localFlow = liquidPoolSnapshot;

    const auto computeDepositedPatchVolumeCubicMeters = [](const LiveBolideCraterLedger* ledger) noexcept -> double {
        if (ledger == nullptr) {
            return 0.0;
        }
        const double cellAreaSquareMeters = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
        double totalVolumeCubicMeters = 0.0;
        for (std::size_t patchIndex = 0U; patchIndex < ledger->depositedVoxelPatches.size(); ++patchIndex) {
            const auto& patch = ledger->depositedVoxelPatches[patchIndex];
            for (const auto& column : patch.columns) {
                totalVolumeCubicMeters += static_cast<double>(column.addedHeightMeters) * cellAreaSquareMeters;
            }
        }
        return totalVolumeCubicMeters;
    };

    // 1. E1 Dry vs Wet physical fragment volume/mass parity across 0.30 m, 1.00 m, and 2.60 m bolides (48 deg).
    double worstFragmentRelativeError = 0.0;
    double worstWetAuthoritativeVolumeError = 0.0;
    double worstDryWetPatchVolumeRelativeError = 0.0;
    double worstDryWetMassRelativeError = 0.0;
    bool allThreeDiametersVerified = true;
    for (const double diameterMeters : {0.30, 1.00, 2.60}) {
        const UpcomingBolideForecast forecast = makeDeterministicBolideForecast(
            catalog, impactTimestamp, impactCore, 0.0, 9'009U, diameterMeters, inclinationRadians, false);
        LiveSurfaceBolideSystem baseSystem{};
        synchronizeLiveSurfaceBolideSystem(baseSystem, 41U, 1U, 42U, earthRadiusMeters,
                                           earthGravityMetersPerSecondSquared, earthEscapeVelocityMetersPerSecond,
                                           advanceBolideTimestamp(impactTimestamp, -5.0));
        activateIncomingBolideForForecast(baseSystem, forecast, dryRelief, 0.0);
        static_cast<void>(advanceLiveSurfaceBolideSystem(baseSystem, advanceBolideTimestamp(impactTimestamp, 0.001),
                                                         dryRelief, solidTarget, catalog, impactUnit, 0.0,
                                                         forecast.eventIdentifier));
        if (baseSystem.ejectaVoxels.empty()) {
            allThreeDiametersVerified = false;
            break;
        }

        double expectedTotalVolumeCubicMeters = 0.0;
        double expectedTotalMassKilograms = 0.0;
        for (const auto& ejecta : baseSystem.ejectaVoxels) {
            const double authoritativeVolume = readBallisticEjectaPhysicalVolumeCubicMeters(ejecta);
            const double cellDepositedVolume = computeBallisticEjectaCellDepositedVolumeCubicMeters(ejecta);
            const double relativeError =
                std::abs(authoritativeVolume - cellDepositedVolume) / std::max(authoritativeVolume, 1.0e-12);
            worstFragmentRelativeError = std::max(worstFragmentRelativeError, relativeError);
            expectedTotalVolumeCubicMeters += authoritativeVolume;
            expectedTotalMassKilograms +=
                authoritativeVolume * static_cast<double>(ejecta.densityKilogramsPerCubicMeter);
        }

        LiveSurfaceBolideSystem drySystem = baseSystem;
        LiveSurfaceBolideSystem wetSystem = baseSystem;
        static_cast<void>(advanceLiveSurfaceBolideSystem(drySystem, advanceBolideTimestamp(impactTimestamp, 35.0),
                                                         dryRelief, solidTarget, catalog, impactUnit, 0.0));
        const auto wetOutcome = advanceLiveSurfaceBolideSystem(wetSystem, advanceBolideTimestamp(impactTimestamp, 35.0),
                                                               wetRelief, solidTarget, catalog, impactUnit, 0.0);
        const double dryDepositedVolume = computeDepositedPatchVolumeCubicMeters(drySystem.craterLedger.get());
        double wetAbsorbedVolume = 0.0;
        double wetAbsorbedMass = 0.0;
        for (const auto& packet : wetOutcome.landedIntoLiquidEjecta) {
            wetAbsorbedVolume += packet.volumeCubicMeters;
            wetAbsorbedMass += packet.massKilograms;
        }
        const double wetAuthoritativeError = std::abs(wetAbsorbedVolume - expectedTotalVolumeCubicMeters) /
                                             std::max(expectedTotalVolumeCubicMeters, 1.0e-12);
        const double patchVolumeRelativeError =
            std::abs(wetAbsorbedVolume - dryDepositedVolume) / std::max(dryDepositedVolume, 1.0e-12);
        const double massRelativeError =
            std::abs(wetAbsorbedMass - expectedTotalMassKilograms) / std::max(expectedTotalMassKilograms, 1.0e-12);
        worstWetAuthoritativeVolumeError = std::max(worstWetAuthoritativeVolumeError, wetAuthoritativeError);
        worstDryWetPatchVolumeRelativeError = std::max(worstDryWetPatchVolumeRelativeError, patchVolumeRelativeError);
        worstDryWetMassRelativeError = std::max(worstDryWetMassRelativeError, massRelativeError);
        allThreeDiametersVerified &= drySystem.ejectaVoxels.empty() && !wetOutcome.landedIntoLiquidEjecta.empty() &&
                                     wetOutcome.landedIntoLiquidEjecta.size() == baseSystem.ejectaVoxels.size() &&
                                     dryDepositedVolume > 0.0;
    }

    // 2. E1 Cap-pruning stress test: 3 rapid 2.60 m impacts at 0.1 s intervals exceeding 2,048 active ejecta cap.
    //    Verifies zero unbound newly spawned fragments (valid causeHistoryEventIdentifier), cap compliance <= 2048,
    //    and conservative volume preservation of pruned in-flight fragments settled into depositedVoxelPatches.
    CausalHistoryLedger stressLedger;
    LiveSurfaceBolideSystem capSystem{};
    capSystem.historyLedger = &stressLedger;
    synchronizeLiveSurfaceBolideSystem(capSystem, 42U, 1U, 42U, earthRadiusMeters, earthGravityMetersPerSecondSquared,
                                       earthEscapeVelocityMetersPerSecond,
                                       advanceBolideTimestamp(impactTimestamp, -5.0));
    for (std::uint64_t impactIndex = 0U; impactIndex < 3U; ++impactIndex) {
        const ExactBolideTimestamp arrivalTime =
            advanceBolideTimestamp(impactTimestamp, 0.1 * static_cast<double>(impactIndex));
        const UpcomingBolideForecast forecast =
            makeDeterministicBolideForecast(catalog, arrivalTime, impactCore, 0.25 * static_cast<double>(impactIndex),
                                            9'100U + impactIndex, 2.60, inclinationRadians, false);
        activateIncomingBolideForForecast(capSystem, forecast, dryRelief, 0.0);
    }

    bool prunedDuringThirdImpact = false;
    bool allActiveBoundAfterPrune = true;
    bool capRespected = true;
    double combinedVolumeAfterThirdImpact = 0.0;
    for (std::uint64_t stepIndex = 0U; stepIndex < 3U; ++stepIndex) {
        const ExactBolideTimestamp stepTime =
            advanceBolideTimestamp(impactTimestamp, 0.1 * static_cast<double>(stepIndex) + 0.005);
        const auto outcome = advanceLiveSurfaceBolideSystem(capSystem, stepTime, dryRelief, solidTarget, catalog,
                                                            impactUnit, 0.0, 9'100U + stepIndex, &stressLedger);
        capRespected &=
            !outcome.mandatoryWriteFailed && capSystem.ejectaVoxels.size() <= maximumActiveBallisticEjectaVoxels;
        for (const auto& ejecta : capSystem.ejectaVoxels) {
            if (ejecta.causeHistoryEventIdentifier == invalidHistoryEventIdentifier) {
                allActiveBoundAfterPrune = false;
            }
        }
        if (stepIndex == 2U) {
            const double depositedAfterPrune = computeDepositedPatchVolumeCubicMeters(capSystem.craterLedger.get());
            double inFlightVolume = 0.0;
            for (const auto& ejecta : capSystem.ejectaVoxels) {
                inFlightVolume += readBallisticEjectaPhysicalVolumeCubicMeters(ejecta);
            }
            prunedDuringThirdImpact = depositedAfterPrune > 10.0;
            combinedVolumeAfterThirdImpact = depositedAfterPrune + inFlightVolume;
        }
    }

    static_cast<void>(advanceLiveSurfaceBolideSystem(capSystem, advanceBolideTimestamp(impactTimestamp, 40.0),
                                                     dryRelief, solidTarget, catalog, impactUnit, 0.0, 0U,
                                                     &stressLedger));
    const double finalSettledDepositedVolume = computeDepositedPatchVolumeCubicMeters(capSystem.craterLedger.get());
    const double capVolumeConservationError = std::abs(finalSettledDepositedVolume - combinedVolumeAfterThirdImpact) /
                                              std::max(combinedVolumeAfterThirdImpact, 1.0);

    const bool passed = allThreeDiametersVerified && worstFragmentRelativeError < 1.0e-12 &&
                        worstWetAuthoritativeVolumeError < 1.0e-12 && worstDryWetMassRelativeError < 1.0e-12 &&
                        worstDryWetPatchVolumeRelativeError < 1.0e-6 && capRespected && allActiveBoundAfterPrune &&
                        prunedDuringThirdImpact && capSystem.ejectaVoxels.empty() &&
                        capVolumeConservationError < 1.0e-6;
    std::printf("  [Core-4 bolide-E1] fragErr=%.2e wetAuthVolErr=%.2e dryWetPatchErr=%.2e dryWetMassErr=%.2e "
                "capOk=%d allBound=%d prunedSettled=%d capVolErr=%.2e\n",
                worstFragmentRelativeError, worstWetAuthoritativeVolumeError, worstDryWetPatchVolumeRelativeError,
                worstDryWetMassRelativeError, capRespected ? 1 : 0, allActiveBoundAfterPrune ? 1 : 0,
                prunedDuringThirdImpact ? 1 : 0, capVolumeConservationError);
    if (!passed) {
        std::fprintf(stderr, "[surfaceBolides] E1 volume parity / cap pruning check FAILED.\n");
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
    const bool p0ContractsPassed = verifyBallisticGravityExactRadiativeCoolingAndEjectaConservation(catalog);
    const bool unboundedHistoryPassed = verifyUnboundedBolideHistoryAndCausalLinks(catalog);
    const bool curtainCompositePassed = verifyMultiScaleCompositeCurtainEjecta(catalog);
    const bool h09AtomicHistoryPassed = verifyBolideHistoryAtomicFailureAndSubSecondPrecision(catalog);
    const bool ejectaParityAndCapPassed = verifyBolideEjectaVolumeParityAndCapPruning(catalog);
    return forecastPassed && physicsPassed && step5HorizonPassed && p0ContractsPassed && unboundedHistoryPassed &&
           curtainCompositePassed && h09AtomicHistoryPassed && ejectaParityAndCapPassed;
}

} // namespace derivean::engine::test
