#include "surface-explorer/LongRangeArchetypeAimTeleportTests.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ApplySurfaceAimTeleport.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/ResolveSurfaceAimTeleport.hpp"
#include "surface-explorer/fn/SampleFarFieldAimSupportElevation.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceExplorer;
using namespace terrainArchetypes;

constexpr double testEarthRadiusMeters = 6'371'000.0;

[[nodiscard]] SurfaceExplorer makeMidLatitudeExplorer() noexcept {
    SurfaceExplorer explorer = placeSurfaceExplorer(glm::normalize(glm::dvec3{0.60, 0.48, 0.64}));
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    return explorer;
}

[[nodiscard]] SurfaceRelief buildOrogenicFoldBeltTestRelief(const SurfaceExplorer& explorer, double baseElevationMeters,
                                                            std::uint64_t revision) {
    const auto grid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, testEarthRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->referenceRadiusMeters = testEarthRadiusMeters;
    planetary->characteristicCellSpacingMeters = 240'000.0;
    planetary->planetSeed = 777'123ULL;
    planetary->sourceRunIdentity = 404U;
    planetary->sourceMatterRevision = revision;
    planetary->sourceCrustalSurfaceRevision = revision;
    planetary->interpolateDelaunay = true;
    planetary->hasPlasticDamage = true;
    planetary->hasAuthoritativeSurfaceWater = true;
    planetary->cellElevationsMeters.assign(cellCount, baseElevationMeters);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(baseElevationMeters));
    planetary->cellSlopeMagnitudes.assign(cellCount, 0.16f);
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 276.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.34f, 0.34f, 0.36f});
    planetary->cellPlasticDamages.assign(cellCount, 0.52f);
    planetary->cellLiquidMassFractions.assign(cellCount, 0.0f);
    planetary->cellMobileFluidDepthMeters.assign(cellCount, 0.0f);
    planetary->cellSolidusTemperaturesKelvin.assign(cellCount, 1'180.0f);
    planetary->cellLiquidusTemperaturesKelvin.assign(cellCount, 1'480.0f);
    planetary->cellHasNearbyMoltenFluid.assign(cellCount, 0U);
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, baseElevationMeters);
    planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, static_cast<float>(explorer.east.x));
    planetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, static_cast<float>(explorer.east.y));
    planetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, static_cast<float>(explorer.east.z));
    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.oxygenPartialPressurePascals = 21'000.0f;
    fields.deformation.felsicSilicateFraction.assign(cellCount, 0.76f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, 46'000.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, 0.52f);
    fields.deformation.signedConvergencePerSecond.assign(cellCount, -2.5e-15f);
    fields.deformation.deviatoricShearRatePerSecond.assign(cellCount, 1.0e-15f);
    fields.deformation.principalStrikeEast.assign(cellCount, 0.35f);
    fields.deformation.principalStrikeNorth.assign(cellCount, 0.9367f);
    fields.deformation.scarpPolarityCrossStrike.assign(cellCount, 0.5f);
    fields.deformation.topographicGradientEast.assign(cellCount, 0.16f);
    fields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    fields.cellSurfaceIronMassFraction.assign(cellCount, 0.04f);
    fields.cellBasaltFreshness.assign(cellCount, 0.0f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 0.0f);
    fields.cellCarbonateThicknessMeters.assign(cellCount, 0.35f);
    fields.cellBiogenicCarbonateThicknessMeters.assign(cellCount, 0.0f);
    fields.cellEvaporiteThicknessMeters.assign(cellCount, 0.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, 0.85f);
    fields.cellMaficVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFelsicVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellGlacialErosionDepthMeters.assign(cellCount, 360.0f);
    fields.cellSoilThicknessMeters.assign(cellCount, 0.25f);
    fields.cellVegetationBiomassKilogramsPerSquareMeter.assign(cellCount, 0.70f);
    fields.cellTopographicReliefSlope.assign(cellCount, 0.16f);
    fields.cellTopographicLaplacianPerMeter.assign(cellCount, 0.0f);
    fields.cellDrainageAreaRatio.assign(cellCount, 1.0f);
    fields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, 2.5e-8f);
    fields.drainage.budykoAridityIndex.assign(cellCount, 0.85f);
    fields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 25.0f);
    fields.drainage.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    fields.drainage.equilibriumSnowIceFraction.assign(cellCount, 0.35f);
    fields.drainage.equilibriumGlacierFraction.assign(cellCount, 0.20f);
    fields.drainage.downhillFlowEast.assign(cellCount, -1.0f);
    fields.drainage.downhillFlowNorth.assign(cellCount, 0.0f);
    fields.aeolian.sandAccumulationPotential.assign(cellCount, 0.0f);
    fields.aeolian.deflationLagPotential.assign(cellCount, 0.0f);
    fields.aeolian.aerodynamicDragLengthMeters.assign(cellCount, 0.25f);
    fields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 6.0f);
    fields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 6.0f);
    fields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);
    refreshPlanetarySurfaceReliefBounds(*planetary);
    return SurfaceRelief{.planetaryCells = std::move(planetary),
                         .sourceRunIdentity = 404U,
                         .sourceMatterRevision = revision,
                         .baseRevision = revision,
                         .revision = revision};
}

struct LocatedArchetypePoint {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double elevationMeters = 0.0;
};

struct ArchetypePeakBandCheck {
    const char* label = "";
    double minimumEastMeters = 0.0, maximumEastMeters = 0.0, halfSouthSpanMeters = 0.0;
    double searchStepMeters = 0.0, filterWidthMeters = 0.0, observerOffsetAboveBaseMeters = 0.0;
    double minimumExpectedDistanceMeters = 0.0, maximumExpectedDistanceMeters = 0.0;
};

[[nodiscard]] SurfaceExplorer aimExplorerAtWorldTarget(SurfaceExplorer explorer, double radiusMeters,
                                                       const SurfaceRelief& relief, glm::dvec3 targetDirectionUnit,
                                                       double targetElevationMeters) noexcept {
    const SurfaceExplorerView view = readSurfaceExplorerView(explorer, radiusMeters, &relief);
    const glm::dvec3 eyeRadialUnit = glm::normalize(surfaceDirectionToWorld(explorer, view.radialUp));
    const double eyeElevationMeters =
        glm::dot(view.eyeMeters - projectSurfaceChart(explorer.chartMeters, radiusMeters), view.radialUp);
    const glm::dvec3 lookWorldUnit =
        glm::normalize(glm::normalize(targetDirectionUnit) * (radiusMeters + targetElevationMeters) -
                       eyeRadialUnit * (radiusMeters + eyeElevationMeters));
    const glm::dvec3 lookLocal{glm::dot(lookWorldUnit, explorer.east), glm::dot(lookWorldUnit, explorer.up),
                               glm::dot(lookWorldUnit, explorer.south)};
    const glm::dvec3 chartUp = surfaceChartUp(explorer.chartMeters, radiusMeters);
    const glm::dvec3 chartEast = surfaceChartEast(chartUp);
    const glm::dvec3 chartSouth = glm::cross(chartEast, chartUp);
    explorer.pitchRadians = std::asin(std::clamp(glm::dot(lookLocal, chartUp), -1.0, 1.0));
    const glm::dvec3 tangentLook = glm::normalize(lookLocal - glm::dot(lookLocal, chartUp) * chartUp);
    const double chartYawRadians = std::atan2(glm::dot(tangentLook, chartEast), -glm::dot(tangentLook, chartSouth));
    explorer.yawRadians =
        std::remainder(chartYawRadians - explorer.terrainChartYawOffsetRadians.value_or(0.0), 2.0 * std::numbers::pi);
    return explorer;
}

[[nodiscard]] LocatedArchetypePoint findExtremeArchetypePoint(const SurfaceExplorer& originExplorer,
                                                              const SurfaceRelief& relief,
                                                              const ArchetypePeakBandCheck& band,
                                                              bool findMaximum) noexcept {
    constexpr ArchetypeDebugSettings debugSettings{};
    LocatedArchetypePoint best{
        .elevationMeters =
            findMaximum ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity(),
    };
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    const double safeStepMeters = std::max(band.searchStepMeters, 1.0);
    const int eastStepCount =
        static_cast<int>(std::floor((band.maximumEastMeters - band.minimumEastMeters) / safeStepMeters));
    const int southStepCount = static_cast<int>(std::floor((2.0 * band.halfSouthSpanMeters) / safeStepMeters));
    for (int eastStep = 0; eastStep <= eastStepCount; ++eastStep) {
        const double eastMeters = band.minimumEastMeters + static_cast<double>(eastStep) * safeStepMeters;
        for (int southStep = 0; southStep <= southStepCount; ++southStep) {
            const double southMeters = -band.halfSouthSpanMeters + static_cast<double>(southStep) * safeStepMeters;
            const glm::dvec3 directionUnit = glm::normalize(surfaceDirectionToWorld(
                originExplorer, {eastMeters / testEarthRadiusMeters, 1.0, southMeters / testEarthRadiusMeters}));
            const auto context = sampleWorldArchetypeContextDirect(
                relief, core::Vector3Double{directionUnit.x, directionUnit.y, directionUnit.z}, testEarthRadiusMeters,
                triangleHint);
            const auto weights = evaluateRegionalArchetype(context, debugSettings);
            const auto sample = evaluateArchetypeLandCornerElevationSample(context.unitDirection, context, weights, 1.0,
                                                                           band.filterWidthMeters);
            const double elevationMeters =
                sample.valid ? sample.solidBedElevationMeters : context.solidSeabedElevationMeters;
            if (findMaximum ? (elevationMeters > best.elevationMeters) : (elevationMeters < best.elevationMeters)) {
                best = {directionUnit, elevationMeters};
            }
        }
    }
    return best;
}

[[nodiscard]] bool verifyFlyingPeakBand(const SurfaceExplorer& originExplorer, const SurfaceRelief& relief,
                                        double baseElevationMeters, const ArchetypePeakBandCheck& band,
                                        double& hitDistanceMetersOut, double& landedGroundMetersOut) {
    const LocatedArchetypePoint peak = findExtremeArchetypePoint(originExplorer, relief, band, true);
    const double originGroundMeters =
        readSurfaceExplorerGroundElevationMeters(originExplorer, testEarthRadiusMeters, &relief);
    SurfaceExplorer flyer = originExplorer;
    flyer.flying = true;
    const double safeObserverElevationMeters =
        std::max(baseElevationMeters + band.observerOffsetAboveBaseMeters, originGroundMeters + 40.0);
    flyer.altitudeMeters = safeObserverElevationMeters - originGroundMeters;
    synchronizeFlightElevationState(flyer, safeObserverElevationMeters, maximumSurfaceAltitudeMeters);
    flyer =
        aimExplorerAtWorldTarget(flyer, testEarthRadiusMeters, relief, peak.unitDirection, peak.elevationMeters - 80.0);

    const auto destination = resolveSurfaceAimTeleport(flyer, &relief, testEarthRadiusMeters);
    if (!destination || !(destination->rayHitDistanceMeters > band.minimumExpectedDistanceMeters) ||
        !(destination->rayHitDistanceMeters < band.maximumExpectedDistanceMeters)) {
        std::fprintf(stderr, "[FAIL] LongRangeArchetypeAim (%s): peak missed (hit=%d distance=%.1f peak=%.1f)\n",
                     band.label, static_cast<int>(destination.has_value()),
                     destination ? destination->rayHitDistanceMeters : 0.0, peak.elevationMeters);
        return false;
    }
    const SurfaceExplorer landed = applySurfaceAimTeleport(flyer, *destination, testEarthRadiusMeters, &relief);
    const double groundMeters = readSurfaceExplorerGroundElevationMeters(landed, testEarthRadiusMeters, &relief);
    if (!(groundMeters > baseElevationMeters + 250.0) ||
        !(destination->targetFeetElevationMeters >= groundMeters + 4.0) ||
        !(landed.absoluteFlightElevationMeters >= groundMeters + 4.0)) {
        std::fprintf(stderr, "[FAIL] LongRangeArchetypeAim (%s): landing invalid (ground=%.1f feet=%.1f)\n", band.label,
                     groundMeters, destination->targetFeetElevationMeters);
        return false;
    }
    hitDistanceMetersOut = destination->rayHitDistanceMeters;
    landedGroundMetersOut = groundMeters;
    return true;
}

} // namespace

bool checkLongRangeArchetypeSurfaceAimTeleport() {
    SurfaceExplorer originExplorer = makeMidLatitudeExplorer();
    static_cast<void>(alignTerrainChart(originExplorer, testEarthRadiusMeters));

    constexpr double baseElevationMeters = 2'150.0;
    const SurfaceRelief orogenicRelief = buildOrogenicFoldBeltTestRelief(originExplorer, baseElevationMeters, 1U);

    // 1. Mid-far (> 5 km), long-range (> 30 km), and ultra-long-range (> 100 km) OrogenicFoldBelt peaks.
    constexpr std::array<ArchetypePeakBandCheck, 3U> peakBands{{
        {">5km-peak", 6'000.0, 12'000.0, 3'000.0, 300.0, 96.0, 2'300.0, 5'000.0, 15'000.0},
        {">30km-peak", 32'000.0, 48'000.0, 10'000.0, 600.0, 240.0, 2'900.0, 30'000.0, 55'000.0},
        {">100km-peak", 105'000.0, 130'000.0, 16'000.0, 1'000.0, 240.0, 5'500.0, 90'000.0, 145'000.0},
    }};
    std::array<double, 3U> peakDistancesMeters{};
    std::array<double, 3U> peakGroundsMeters{};
    for (std::size_t bandIndex = 0U; bandIndex < peakBands.size(); ++bandIndex) {
        if (!verifyFlyingPeakBand(originExplorer, orogenicRelief, baseElevationMeters, peakBands[bandIndex],
                                  peakDistancesMeters[bandIndex], peakGroundsMeters[bandIndex])) {
            return false;
        }
    }

    // 2. Deep alpine valley walk (> 5 km): lands cleanly above the true Band A valley floor (< 2,050 m).
    const LocatedArchetypePoint valleyFloor =
        findExtremeArchetypePoint(originExplorer, orogenicRelief, peakBands[0U], false);
    SurfaceExplorer valleyWalker = originExplorer;
    valleyWalker.flying = false;
    valleyWalker.altitudeMeters =
        std::max(0.0, (baseElevationMeters + 12'000.0) - readSurfaceExplorerGroundElevationMeters(
                                                             originExplorer, testEarthRadiusMeters, &orogenicRelief));
    valleyWalker = aimExplorerAtWorldTarget(valleyWalker, testEarthRadiusMeters, orogenicRelief,
                                            valleyFloor.unitDirection, valleyFloor.elevationMeters);
    const auto valleyDestination = resolveSurfaceAimTeleport(valleyWalker, &orogenicRelief, testEarthRadiusMeters);
    if (!valleyDestination || !(valleyDestination->rayHitDistanceMeters > 5'000.0)) {
        std::fprintf(stderr, "[FAIL] LongRangeArchetypeAim: >5 km valley floor missed\n");
        return false;
    }
    const SurfaceExplorer valleyLanded =
        applySurfaceAimTeleport(valleyWalker, *valleyDestination, testEarthRadiusMeters, &orogenicRelief);
    const double valleyGroundMeters =
        readSurfaceExplorerGroundElevationMeters(valleyLanded, testEarthRadiusMeters, &orogenicRelief);
    const double valleyFeetMeters = valleyGroundMeters + valleyLanded.altitudeMeters;
    if (!(valleyGroundMeters < baseElevationMeters - 100.0) || !(valleyFeetMeters >= valleyGroundMeters + 0.30) ||
        !(valleyFeetMeters <= valleyGroundMeters + 6.0)) {
        std::fprintf(stderr, "[FAIL] LongRangeArchetypeAim: valley walk landing invalid (ground=%.1f feet=%.1f)\n",
                     valleyGroundMeters, valleyFeetMeters);
        return false;
    }

    // 3. Super-high alpine planet (> 25 km base + peaks): outer relief sphere (+3,000 m margin) never clips peaks.
    constexpr double superHighBaseMeters = 24'600.0;
    const SurfaceRelief highRelief = buildOrogenicFoldBeltTestRelief(originExplorer, superHighBaseMeters, 2U);
    double superHighDistanceMeters = 0.0, superHighGroundMeters = 0.0;
    constexpr ArchetypePeakBandCheck superHighBand{">25km-envelope", 8'000.0, 14'000.0, 3'000.0, 350.0, 120.0,
                                                   2'800.0,          5'000.0, 20'000.0};
    if (!verifyFlyingPeakBand(originExplorer, highRelief, superHighBaseMeters, superHighBand, superHighDistanceMeters,
                              superHighGroundMeters) ||
        !(superHighGroundMeters > 25'100.0)) {
        return false;
    }

    // 4. Observer-independent CPU base elevation: far-field support elevation must match local ground elevation
    //    bit-for-bit at the exact same world direction regardless of camera chart anchor or ray distance.
    {
        const LocatedArchetypePoint referencePeak =
            findExtremeArchetypePoint(originExplorer, orogenicRelief, peakBands[0U], true);
        std::uint32_t hintIndex = invalidDelaunayTriangleHint;
        const FarFieldSupportColumnSample farSupport = surfaceExplorer::detail::sampleFarFieldAimSupportColumn(
            &orogenicRelief, referencePeak.unitDirection, testEarthRadiusMeters, hintIndex);
        SurfaceExplorer remoteObserver = originExplorer;
        remoteObserver.up = glm::normalize(referencePeak.unitDirection);
        glm::dvec3 remoteEast{};
        glm::dvec3 remoteNorth{};
        surfaceExplorer::detail::computeSphericalEastNorthAxes(remoteObserver.up, remoteEast, remoteNorth);
        remoteObserver.east = remoteEast;
        remoteObserver.south = -remoteNorth;
        remoteObserver.chartMeters = {0.0, 0.0};
        const double localGroundAtPeakMeters =
            readSurfaceExplorerGroundElevationMeters(remoteObserver, testEarthRadiusMeters, &orogenicRelief);
        if (std::abs(farSupport.solidElevationMeters - localGroundAtPeakMeters) > 1.0e-9) {
            std::fprintf(stderr,
                         "[FAIL] LongRangeArchetypeAim: observer-independent base elevation mismatch "
                         "(farSupport=%.6fm localGround=%.6fm)\n",
                         farSupport.solidElevationMeters, localGroundAtPeakMeters);
            return false;
        }
    }

    std::printf("[long-range-archetype-aim] PASS peak5km=%.1fm(d=%.1fm) peak30km=%.1fm(d=%.1fm) "
                "peak100km=%.1fm(d=%.1fm) valleyWalk=%.1fm superHigh=%.1fm\n",
                peakGroundsMeters[0U], peakDistancesMeters[0U], peakGroundsMeters[1U], peakDistancesMeters[1U],
                peakGroundsMeters[2U], peakDistancesMeters[2U], valleyGroundMeters, superHighGroundMeters);
    return true;
}

} // namespace derivean::engine::test
