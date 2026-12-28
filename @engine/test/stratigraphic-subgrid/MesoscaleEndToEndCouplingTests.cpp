#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"
#include "planet-view/fn/BuildSurfaceCausalAttribution.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "regional-landscape/fn/EvaluateMesoscaleFocusHandoff.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "stratigraphic-subgrid/MesoscaleCouplingTestFixture.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::engine::test {

bool verifyMesoscaleEndToEndStratifiedCoupling() {
    using namespace derivean::engine::regionalLandscape;
    using namespace derivean::engine::brittleDiscontinuity;

    if (!detail::verifyBreaklineAntiGibbsSharpness()) {
        return false;
    }

    core::WorkQueue fourThreadQueue(4U);
    const planetRun::Snapshot snapshot = detail::buildStratifiedMountainSnapshot(fourThreadQueue);
    const auto& columns = *snapshot.columns();
    const double radiusMeters = columns.parameters.referenceRadiusMeters;

    const auto reliefData = surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, &fourThreadQueue);
    const auto preparedRelief = surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!reliefData || !preparedRelief || !reliefData->relief.processFields.regionalLandscapeCache) {
        std::printf("[MesoscaleCoupling] FAIL: relief/cache initialization failed\n");
        return false;
    }

    // 1. Cross-tile < 1e-6 m seam continuity across adjacent 16 m mesoscale tiles cut obliquely by a 50 km Okada
    // discontinuity plane, incised valley, and perched subsurface fluid table.
    const auto& regionalCache = *reliefData->relief.processFields.regionalLandscapeCache;
    const std::uint32_t mesoscaleTilesPerFace = computeMesoscaleTilesPerCubeFace(regionalCache.tilesPerCubeFace());
    const glm::dvec3 highlandCenter = glm::normalize(glm::dvec3{1.0, 0.15, 0.12});
    const glm::dvec3 probeAnchor = detail::offsetDirectionOnSphere(highlandCenter, radiusMeters, 220'000.0, 80'000.0);
    const RegionalTileBlendSet anchorBlend =
        evaluateMesoscaleTileBlendSet(probeAnchor, radiusMeters, mesoscaleTilesPerFace);
    const RegionalLandscapeTileKey seamKey = anchorBlend.entries[0U].tileKey;
    const glm::dvec3 exactSeamDirection = mesoscaleTileGridNodeToUnitDirection(
        seamKey, mesoscaleTilesPerFace, static_cast<double>(mesoscaleTileApronCells),
        static_cast<double>(mesoscaleTileApronCells) + 0.5 * static_cast<double>(mesoscaleTileCoreCells));

    const RegionalLandscapeCache seamCache(RegionalLandscapeCacheConfiguration{
        .grid = columns.grid,
        .sourceColumns = snapshot.sample->columns,
        .planetRadiusMeters = radiusMeters,
        .planetSeed = snapshot.planetSeed,
    });
    RegionalLandscapeQueryContext regionalProbeContext{
        .processFields = &reliefData->relief.processFields,
        .hydrosphere = &reliefData->relief.hydrosphere,
        .cellPlasticDamages = reliefData->relief.cellPlasticDamages,
        .cellLiquidMassFractions = reliefData->relief.cellLiquidMassFractions,
        .hasAuthoritativeSurfaceWater = reliefData->relief.hasAuthoritativeSurfaceWater,
        .filterWidthMeters = 0.0,
        .workQueue = &fourThreadQueue,
        .enableMesoscaleStratifiedRefinement = false,
    };
    const auto seamLocation = world::voronoiSphere::locateDelaunayBarycentric(
        *columns.grid, core::Vector3Double{exactSeamDirection.x, exactSeamDirection.y, exactSeamDirection.z});
    double seamMacroElevation = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        seamMacroElevation +=
            seamLocation.barycentricWeights[corner] * columns.elevationMeters[seamLocation.vertexCellIndices[corner]];
    }
    const RegionalLandscapeSample seamRegional = seamCache.sample(exactSeamDirection, regionalProbeContext);
    const double seamReferenceElevationMeters = seamMacroElevation + seamRegional.elevationDeltaMeters;

    glm::dvec3 eastUnit{1.0, 0.0, 0.0};
    glm::dvec3 northUnit{0.0, 1.0, 0.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(exactSeamDirection, eastUnit, northUnit);
    const glm::dvec3 obliqueStrike = glm::normalize(eastUnit * 0.7 + northUnit * 0.71414284);
    const glm::dvec3 obliqueUpDip = glm::normalize(glm::cross(exactSeamDirection, obliqueStrike));
    const double dipRadians = 52.0 * degreesToRadiansFactor;
    const std::array<ShearDiscontinuityPlane, 1U> obliqueFiftyKilometerPlane{ShearDiscontinuityPlane{
        .centerOriginDirection = exactSeamDirection,
        .strikeUnitDirection = obliqueStrike,
        .upDipHorizontalUnitDirection = obliqueUpDip,
        .radialUpUnitDirection = exactSeamDirection,
        .referenceElevationMeters = seamReferenceElevationMeters,
        .strikeLengthMeters = 50'000.0,
        .downDipWidthMeters = 18'000.0,
        .lowerEdgeDepthMeters = 18'000.0 * std::sin(dipRadians),
        .dipAngleRadians = dipRadians,
        .strikeSlipMeters = 120.0,
        .dipSlipMeters = 320.0,
        .poissonRatio = 0.25,
        // Keep the underlying fine-clastic aquitard (horizon 1) sealed so perched horizon 2 discharges physically at
        // the scarp outcrop contact rather than relying on non-conserving Picard head overshoot.
        .crushedZonePeakDamageFraction = 0.0,
    }};

    const RegionalLandscapeQueryContext seamContext{
        .processFields = &reliefData->relief.processFields,
        .hydrosphere = &reliefData->relief.hydrosphere,
        .cellPlasticDamages = reliefData->relief.cellPlasticDamages,
        .cellLiquidMassFractions = reliefData->relief.cellLiquidMassFractions,
        .hasAuthoritativeSurfaceWater = reliefData->relief.hasAuthoritativeSurfaceWater,
        .filterWidthMeters = 0.25,
        .workQueue = &fourThreadQueue,
        .explicitDiscontinuityPlanes = obliqueFiftyKilometerPlane,
        .enableMesoscaleStratifiedRefinement = true,
    };

    double maximumSeamElevationJumpMeters = 0.0;
    double maximumSeamHeadJumpMeters = 0.0;
    double maximumSeamSeepageJump = 0.0;
    double minimumScarpSampleMeters = 1.0e9;
    double maximumScarpSampleMeters = -1.0e9;
    bool observedMesoscaleActive = false;
    bool observedOutcropSeepage = false;
    std::uint32_t minimumExposedHorizon = 99U;
    std::uint32_t maximumExposedHorizon = 0U;

    for (const double alongSeamMeters : {-320.0, -160.0, 120.0, 280.0}) {
        const glm::dvec3 seamPoint =
            detail::offsetDirectionOnSphere(exactSeamDirection, radiusMeters, 0.0, alongSeamMeters);
        const glm::dvec3 westEpsilon = detail::offsetDirectionOnSphere(seamPoint, radiusMeters, -1.0e-8, 0.0);
        const glm::dvec3 eastEpsilon = detail::offsetDirectionOnSphere(seamPoint, radiusMeters, 1.0e-8, 0.0);
        const RegionalLandscapeSample westSample = seamCache.sample(westEpsilon, seamContext);
        const RegionalLandscapeSample eastSample = seamCache.sample(eastEpsilon, seamContext);
        observedMesoscaleActive = observedMesoscaleActive || westSample.mesoscaleStratified.applied;
        maximumSeamElevationJumpMeters =
            std::max(maximumSeamElevationJumpMeters,
                     std::abs(westSample.elevationDeltaMeters - eastSample.elevationDeltaMeters));
        maximumSeamHeadJumpMeters = std::max(maximumSeamHeadJumpMeters,
                                             std::abs(westSample.mesoscaleStratified.subsurfaceFluidTableHeadMeters -
                                                      eastSample.mesoscaleStratified.subsurfaceFluidTableHeadMeters));
        maximumSeamSeepageJump = std::max(
            maximumSeamSeepageJump,
            std::abs(static_cast<double>(westSample.mesoscaleStratified.seepageFaceDischargeCubicMetersPerSecond) -
                     static_cast<double>(eastSample.mesoscaleStratified.seepageFaceDischargeCubicMetersPerSecond)));
        minimumScarpSampleMeters = std::min(minimumScarpSampleMeters, westSample.elevationDeltaMeters);
        maximumScarpSampleMeters = std::max(maximumScarpSampleMeters, westSample.elevationDeltaMeters);
    }

    // 2. End-to-end 2D valley & scarp scan verifying distinct exposed horizons, active outcrop seepage, and
    // InspectPosition.
    double peakSeepageDischarge = 0.0;
    double peakWetnessAtSeepage = 0.0;
    double peakSaturatedThickness = 0.0;
    std::array<std::uint32_t, 5U> horizonHistogram{};
    for (int northIndex = -24; northIndex <= 24; ++northIndex) {
        for (int eastIndex = -24; eastIndex <= 24; ++eastIndex) {
            const glm::dvec3 probeDirection =
                detail::offsetDirectionOnSphere(exactSeamDirection, radiusMeters, static_cast<double>(eastIndex) * 16.0,
                                                static_cast<double>(northIndex) * 16.0);
            const RegionalLandscapeSample sample = seamCache.sample(probeDirection, seamContext);
            const std::uint32_t horizon = sample.mesoscaleStratified.exposedStratigraphicHorizonIndex;
            horizonHistogram[std::min<std::uint32_t>(horizon, 4U)] += 1U;
            minimumExposedHorizon = std::min(minimumExposedHorizon, horizon);
            maximumExposedHorizon = std::max(maximumExposedHorizon, horizon);
            peakSaturatedThickness =
                std::max<double>(peakSaturatedThickness, sample.mesoscaleStratified.subsurfaceSaturatedThicknessMeters);
            if (sample.mesoscaleStratified.hasActiveOutcropSeepage ||
                sample.mesoscaleStratified.seepageFaceDischargeCubicMetersPerSecond > 0.0f) {
                observedOutcropSeepage = true;
                peakSeepageDischarge = std::max<double>(
                    peakSeepageDischarge, sample.mesoscaleStratified.seepageFaceDischargeCubicMetersPerSecond);
                peakWetnessAtSeepage =
                    std::max<double>(peakWetnessAtSeepage, sample.mesoscaleStratified.seepageFaceWetnessWeight);
            }
        }
    }

    const core::Vector3Double inspectSurfacePosition{
        exactSeamDirection.x * (radiusMeters + 100.0),
        exactSeamDirection.y * (radiusMeters + 100.0),
        exactSeamDirection.z * (radiusMeters + 100.0),
    };
    const auto inspectedReading =
        planetView::inspectPosition(snapshot, inspectSurfacePosition, true, &fourThreadQueue, preparedRelief.get());
    const bool inspectWired = inspectedReading.surfaceAttribution.has_value() &&
                              inspectedReading.surfaceAttribution->usedMesoscaleStratifiedSolver;

    // 3. 1T == 4T bitwise determinism on mesoscale-coupled RegionalLandscapeCache.
    const RegionalLandscapeCache singleThreadCache(RegionalLandscapeCacheConfiguration{
        .grid = columns.grid,
        .sourceColumns = snapshot.sample->columns,
        .planetRadiusMeters = radiusMeters,
        .planetSeed = snapshot.planetSeed,
    });
    RegionalLandscapeQueryContext singleThreadContext = seamContext;
    singleThreadContext.workQueue = nullptr;
    const RegionalLandscapeSample singleSample = singleThreadCache.sample(exactSeamDirection, singleThreadContext);
    const RegionalLandscapeSample fourThreadSample = seamCache.sample(exactSeamDirection, seamContext);
    const bool mesoscaleBitwiseDeterministic =
        std::bit_cast<std::uint64_t>(singleSample.elevationDeltaMeters) ==
            std::bit_cast<std::uint64_t>(fourThreadSample.elevationDeltaMeters) &&
        std::bit_cast<std::uint64_t>(singleSample.mesoscaleStratified.subsurfaceFluidTableHeadMeters) ==
            std::bit_cast<std::uint64_t>(fourThreadSample.mesoscaleStratified.subsurfaceFluidTableHeadMeters) &&
        std::bit_cast<std::uint32_t>(singleSample.mesoscaleStratified.seepageFaceDischargeCubicMetersPerSecond) ==
            std::bit_cast<std::uint32_t>(fourThreadSample.mesoscaleStratified.seepageFaceDischargeCubicMetersPerSecond);

    // 4. Outer focus-domain C^2 smooth handoff check.
    const MesoscaleFocusDomain focusDomain{
        .active = true,
        .centerUnitDirection = exactSeamDirection,
        .innerFullRadiusMeters = 1'000.0,
        .outerHandoffRadiusMeters = 2'000.0,
    };
    const bool focusHandoffValid =
        (evaluateMesoscaleFocusHandoffWeight(focusDomain, exactSeamDirection, radiusMeters) == 1.0) &&
        (evaluateMesoscaleFocusHandoffWeight(
             focusDomain, detail::offsetDirectionOnSphere(exactSeamDirection, radiusMeters, 2'500.0, 0.0),
             radiusMeters) == 0.0);

    const double faultReliefContrastMeters = maximumScarpSampleMeters - minimumScarpSampleMeters;
    if (!(observedMesoscaleActive && maximumSeamElevationJumpMeters < 1.0e-6 && maximumSeamHeadJumpMeters < 1.0e-6 &&
          maximumSeamSeepageJump < 1.0e-6 && faultReliefContrastMeters > 40.0 &&
          maximumExposedHorizon > minimumExposedHorizon && observedOutcropSeepage && inspectWired &&
          mesoscaleBitwiseDeterministic && focusHandoffValid)) {
        std::printf("[MesoscaleCoupling] FAIL: active=%d seamZ=%.3e seamH=%.3e seamQ=%.3e scarp=%.1f m horizons=%u..%u "
                    "hist=[%u,%u,%u,%u] sat=%.3f precip=%.3e seep=%d(%.3e) inspect=%d bitwise=%d focus=%d\n",
                    observedMesoscaleActive ? 1 : 0, maximumSeamElevationJumpMeters, maximumSeamHeadJumpMeters,
                    maximumSeamSeepageJump, faultReliefContrastMeters, minimumExposedHorizon, maximumExposedHorizon,
                    horizonHistogram[0U], horizonHistogram[1U], horizonHistogram[2U], horizonHistogram[3U],
                    peakSaturatedThickness,
                    static_cast<double>(reliefData->relief.processFields.drainage
                                            .grossPrecipitationMetersPerSecond[seamLocation.nearestCellIndex]),
                    observedOutcropSeepage ? 1 : 0, peakSeepageDischarge, inspectWired ? 1 : 0,
                    mesoscaleBitwiseDeterministic ? 1 : 0, focusHandoffValid ? 1 : 0);
        return false;
    }
    std::printf("[mesoscale-e2e] seamZ=%.3e m seamH=%.3e m seamQ=%.3e scarp=%.1f m horizons=%u..%u seep=%.3e(wet=%.2f) "
                "inspect=1 1T==4T=1 PASS\n",
                maximumSeamElevationJumpMeters, maximumSeamHeadJumpMeters, maximumSeamSeepageJump,
                faultReliefContrastMeters, minimumExposedHorizon, maximumExposedHorizon, peakSeepageDischarge,
                peakWetnessAtSeepage);
    return true;
}

} // namespace derivean::engine::test
