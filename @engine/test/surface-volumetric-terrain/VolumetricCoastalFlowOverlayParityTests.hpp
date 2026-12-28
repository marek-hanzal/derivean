#pragma once

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-volumetric-terrain/SubmergedLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricShallowWaterAndAnchorParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricWaterFlowImpact.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::engine::test::volumetricCoastalFlowParity {

[[nodiscard]] inline std::shared_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot> makeCoastalFlowRingSnapshot(
    const surfaceExplorer::SurfaceExplorer& explorer, glm::dvec3 centerDirectionUnit, double frontEastMeters,
    float mobileDepthMeters, float accretedBedMeters, float activeTemperatureKelvin, std::uint64_t patchRevision) {
    using namespace surfaceExplorer;
    auto snapshot = volumetricShallowWaterParity::makeTestSurfaceFlowPatch(
        explorer, centerDirectionUnit, SurfaceFlowFluidKind::Magma, 0.0, 0.0f, 288.0f, patchRevision, false);
    constexpr std::uint32_t gridSide = 128U;
    constexpr std::size_t cellCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    snapshot->halfExtentMeters = 128.0;
    snapshot->edgeBlendMarginMeters = 30.0;
    snapshot->minimumNormalDot = std::cos(192.0 / volumetricFixtures::testEarthRadiusMeters);
    snapshot->gridSideCells = gridSide;
    snapshot->maximumElevationMeters = 1.5;
    snapshot->surfaceElevationMeters.assign(cellCount, 0.0);
    snapshot->temperatureKelvin.assign(cellCount, 288.0f);
    snapshot->bulkTemperatureKelvin.assign(cellCount, 288.0f);
    snapshot->liquidMassFraction.assign(cellCount, 0.0f);
    snapshot->mobileDepthMeters.assign(cellCount, 0.0f);
    snapshot->accretedBedThicknessMeters.assign(cellCount, 0.0f);
    snapshot->matteAlbedoRgb.assign(cellCount, glm::vec3{0.02f, 0.05f, 0.10f});
    snapshot->initialWaterMask.assign(cellCount, 0U);
    for (std::size_t row = 0U; row < gridSide; ++row) {
        for (std::size_t column = 0U; column < gridSide; ++column) {
            if (-128.0 + (static_cast<double>(column) + 0.5) * 2.0 >= frontEastMeters) {
                const std::size_t cellIndex = row * gridSide + column;
                snapshot->surfaceElevationMeters[cellIndex] = 1.5;
                snapshot->temperatureKelvin[cellIndex] = activeTemperatureKelvin;
                snapshot->bulkTemperatureKelvin[cellIndex] = activeTemperatureKelvin;
                snapshot->liquidMassFraction[cellIndex] = mobileDepthMeters > 0.0f ? 1.0f : 0.0f;
                snapshot->mobileDepthMeters[cellIndex] = mobileDepthMeters;
                snapshot->accretedBedThicknessMeters[cellIndex] = accretedBedMeters;
                snapshot->matteAlbedoRgb[cellIndex] = glm::vec3{0.06f, 0.05f, 0.04f};
            }
        }
    }
    return snapshot;
}

[[nodiscard]] inline bool checkCoastalFlowOverlayAndDrawdownParity() {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;
    using namespace submergedOverlayParity;
    using namespace volumetricFixtures;
    using namespace volumetricShallowWaterParity;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto directionAtChart = [&](glm::dvec2 chartMeters) noexcept -> glm::dvec3 {
        return glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / testEarthRadiusMeters, 1.0, chartMeters.y / testEarthRadiusMeters}));
    };

    const auto deepOceanPlanet = buildSyntheticWaterBasinPlanet(explorer, -80.0, 288.0f, 0.0f, 0.0f);
    const auto deepSeaIcePlanet = buildSyntheticWaterBasinPlanet(explorer, -80.0, 252.0f, 0.99f, 2.4f);

    std::uint32_t hint = invalidDelaunayTriangleHint;
    glm::dvec2 floeChartMeters{0.0, 0.0};
    for (int probeStep = 0; probeStep < 32; ++probeStep) {
        floeChartMeters = {static_cast<double>(probeStep) * 4.0, 0.0};
        if (sampleVolumetricTerrainColumn(explorer, *deepSeaIcePlanet, testEarthRadiusMeters, floeChartMeters, hint,
                                          0.25, 1.0)
                .consolidatedSeaIce) {
            break;
        }
    }

    // 1. P1: Untouched open ocean & polar consolidated sea ice inside a 128 m coastal non-water SWE disk keep
    //    ocean.hasWater == true, intact 2.5D water/sea-ice optics, and zero elevation drop.
    const auto coastalMoltenFlow = makeCoastalFlowRingSnapshot(explorer, explorer.up, 0.0, 1.5f, 0.0f, 1'450.0f, 1U);
    const auto coastalSolidifiedFlow = makeCoastalFlowRingSnapshot(explorer, explorer.up, 0.0, 0.0f, 1.5f, 620.0f, 2U);
    const auto seaIceCoastalFlow = makeCoastalFlowRingSnapshot(
        explorer, directionAtChart({floeChartMeters.x + 20.0, 0.0}), 0.0, 1.5f, 0.0f, 1'450.0f, 3U);

    const SurfaceRelief oceanFlowRelief{
        .planetaryCells = deepOceanPlanet, .localFlow = coastalMoltenFlow, .baseRevision = 1U, .revision = 1U};
    const SurfaceRelief oceanSolidifiedRelief{
        .planetaryCells = deepOceanPlanet, .localFlow = coastalSolidifiedFlow, .baseRevision = 1U, .revision = 2U};
    const SurfaceRelief seaIceFlowRelief{
        .planetaryCells = deepSeaIcePlanet, .localFlow = seaIceCoastalFlow, .baseRevision = 1U, .revision = 3U};

    double untouchedOceanElevationMeters = 0.0;
    const SurfaceMaterialSample untouchedOceanSample = sampleSurfaceReliefWithHint(
        oceanFlowRelief, directionAtChart({-20.0, 0.0}), hint, &untouchedOceanElevationMeters);
    double untouchedSeaIceElevationMeters = 0.0;
    const SurfaceMaterialSample untouchedSeaIceSample = sampleSurfaceReliefWithHint(
        seaIceFlowRelief, directionAtChart(floeChartMeters), hint, &untouchedSeaIceElevationMeters);
    const bool untouchedOceanAndSeaIcePreserved =
        untouchedOceanSample.oceanSurfaceDecomposition.hasWater && std::abs(untouchedOceanElevationMeters) < 1.0e-3 &&
        untouchedSeaIceSample.oceanSurfaceDecomposition.hasWater &&
        untouchedSeaIceSample.oceanSurfaceDecomposition.seaIceBlendWeight >= volumetricConsolidatedSeaIceThreshold &&
        untouchedSeaIceSample.opticalProperties.snowIceCover > 0.25f && untouchedSeaIceElevationMeters > 0.05;

    // 2. P2-1: Coastal front occupancy parity across weight in (0, 0.42] (localEast = -0.20 m -> weightEast = 0.40)
    //    and zero front shift when mobile flow solidifies into accreted bed.
    const auto sampleOceanColumn = [&](const SurfaceRelief& relief, glm::dvec2 chartMeters) noexcept {
        return sampleVolumetricTerrainColumn(explorer, *deepOceanPlanet, testEarthRadiusMeters, chartMeters, hint, 0.25,
                                             1.0, nullptr, nullptr, &relief, true);
    };
    const glm::dvec3 frontDeadZoneDirection = directionAtChart({-0.20, 0.0});
    const double deadZoneThicknessMeters =
        sampleLocalSurfaceFlowMagmaThicknessMeters(*coastalMoltenFlow, frontDeadZoneDirection);
    const VolumetricTerrainColumnContext deadZoneColumn = sampleOceanColumn(oceanFlowRelief, {-0.20, 0.0});
    double deadZonePlanarElevationMeters = 0.0;
    const SurfaceMaterialSample deadZonePlanarSample =
        sampleSurfaceReliefWithHint(oceanFlowRelief, frontDeadZoneDirection, hint, &deadZonePlanarElevationMeters);

    const glm::dvec3 frontRampDirection = directionAtChart({0.20, 0.0});
    const double moltenRampThicknessMeters =
        sampleLocalSurfaceFlowMagmaThicknessMeters(*coastalMoltenFlow, frontRampDirection);
    const double solidifiedRampThicknessMeters =
        sampleLocalSurfaceFlowMagmaThicknessMeters(*coastalSolidifiedFlow, frontRampDirection);
    const VolumetricTerrainColumnContext moltenFrontColumn = sampleOceanColumn(oceanFlowRelief, {0.20, 0.0});
    const VolumetricTerrainColumnContext solidifiedFrontColumn = sampleOceanColumn(oceanSolidifiedRelief, {0.20, 0.0});
    const VolumetricTerrainColumnContext solidifiedDeadZoneColumn =
        sampleOceanColumn(oceanSolidifiedRelief, {-0.20, 0.0});
    const VolumetricTerrainColumnContext solidifiedInteriorColumn =
        sampleOceanColumn(oceanSolidifiedRelief, {6.0, 0.0});
    const auto makeTwoPairCorners = [](double occupiedWeight, float mobileMeters, float accretedMeters) noexcept {
        const ShorelineBlendCornerSample emptyCorner{
            .temperatureKelvin = 288.0f, .bulkTemperatureKelvin = 288.0f, .matteAlbedoRgb = {0.02f, 0.05f, 0.10f}};
        ShorelineBlendCornerSample secondCorner = emptyCorner;
        secondCorner.bilinearWeight = 1.0 - occupiedWeight;
        const ShorelineBlendCornerSample occupiedCorner{
            .temperatureKelvin = 1'450.0f,
            .bulkTemperatureKelvin = 1'450.0f,
            .liquidMassFraction = mobileMeters > 0.0f ? 1.0f : 0.0f,
            .mobileDepthMeters = mobileMeters,
            .accretedBedThicknessMeters = accretedMeters,
            .matteAlbedoRgb = {0.06f, 0.05f, 0.04f},
            .bilinearWeight = occupiedWeight,
        };
        return std::array<ShorelineBlendCornerSample, 4U>{{occupiedCorner, secondCorner, emptyCorner, emptyCorner}};
    };
    const auto moltenDead = blendFourCornerShorelineOverlayAttributes(makeTwoPairCorners(0.40, 1.5f, 0.0f), false);
    const auto solidDead = blendFourCornerShorelineOverlayAttributes(makeTwoPairCorners(0.40, 0.0f, 1.5f), false);
    const auto moltenRamp = blendFourCornerShorelineOverlayAttributes(makeTwoPairCorners(0.55, 1.5f, 0.0f), false);
    const auto solidRamp = blendFourCornerShorelineOverlayAttributes(makeTwoPairCorners(0.55, 0.0f, 1.5f), false);
    const bool directShorelineBlendParity =
        moltenDead.shorelineOccupancyBlend == 0.0f && solidDead.shorelineOccupancyBlend == 0.0f &&
        glm::length(moltenDead.matteAlbedoRgb - solidDead.matteAlbedoRgb) < 1.0e-6f &&
        std::abs(moltenRamp.shorelineOccupancyBlend - solidRamp.shorelineOccupancyBlend) < 1.0e-6f &&
        glm::length(moltenRamp.matteAlbedoRgb - solidRamp.matteAlbedoRgb) < 1.0e-6f &&
        solidRamp.mobileDepthMeters == 0.0f && moltenRamp.mobileDepthMeters > 0.5f;

    const bool coastalFrontAndSolidificationParity =
        directShorelineBlendParity && deadZoneThicknessMeters == 0.0 && deadZoneColumn.hasWater &&
        std::abs(deadZoneColumn.solidBedElevationMeters + 64.0) < 1.0e-3 &&
        deadZonePlanarSample.oceanSurfaceDecomposition.hasWater && moltenRampThicknessMeters > 0.5 &&
        std::abs(moltenRampThicknessMeters - solidifiedRampThicknessMeters) < 1.0e-6 &&
        solidifiedDeadZoneColumn.hasWater &&
        std::abs(solidifiedDeadZoneColumn.solidBedElevationMeters + 64.0) < 1.0e-3 &&
        moltenFrontColumn.hasWater == solidifiedFrontColumn.hasWater &&
        std::abs(moltenFrontColumn.solidBedElevationMeters - solidifiedFrontColumn.solidBedElevationMeters) < 1.0e-6 &&
        !solidifiedInteriorColumn.hasWater && std::abs(solidifiedInteriorColumn.solidBedElevationMeters - 1.5) < 1.0e-3;

    // 3. P2-2: Outer 98..128 m blend ring over -80 m (-64 m clamped) ocean preserves water wherever blended bed < 0 m.
    const glm::dvec2 outerRingChartMeters{113.0, 0.0};
    const VolumetricTerrainColumnContext outerRingColumn = sampleOceanColumn(oceanFlowRelief, outerRingChartMeters);
    double outerRingPlanarElevationMeters = 0.0;
    const SurfaceMaterialSample outerRingPlanarSample = sampleSurfaceReliefWithHint(
        oceanFlowRelief, directionAtChart(outerRingChartMeters), hint, &outerRingPlanarElevationMeters);
    const VolumetricTerrainColumnContext innerActiveColumn = sampleOceanColumn(oceanFlowRelief, {60.0, 0.0});
    const bool outerBlendRingWaterPreserved =
        outerRingColumn.hasWater && outerRingColumn.solidBedElevationMeters < -10.0 &&
        outerRingPlanarSample.oceanSurfaceDecomposition.hasWater && std::abs(outerRingPlanarElevationMeters) < 1.0e-3 &&
        std::abs(outerRingPlanarSample.oceanSurfaceDecomposition.solidBedElevationMeters -
                 outerRingColumn.solidBedElevationMeters) < 1.0e-3 &&
        !innerActiveColumn.hasWater && std::abs(innerActiveColumn.solidBedElevationMeters - 1.5) < 1.0e-3;

    // 4. P2-3: Coastal Water SWE drawdown in the (1.0e-4, 1.0e-3] m band (5.0e-4 m) on a temperate (sea-ice-free)
    //    ocean triggers drained detection, non-zero drawdownSignature (with seaIceWaveSignature == 0), footprint
    //    overlap, and selective brick-cache eviction.
    const auto temperateCoastalPlanet = buildSyntheticWaterBasinPlanet(explorer, -1.5, 288.0f, 0.0f, 0.0f);
    const SurfaceRelief coastalBaseRelief{.planetaryCells = temperateCoastalPlanet, .baseRevision = 1U, .revision = 1U};
    const auto deadbandDrawdownFlow = makeTestSurfaceFlowPatch(
        explorer, directionAtChart(floeChartMeters), SurfaceFlowFluidKind::Water, -1.4995, 5.0e-4f, 288.0f, 1U, true);
    const SurfaceRelief deadbandRelief{.planetaryCells = temperateCoastalPlanet,
                                       .localFlow = deadbandDrawdownFlow,
                                       .baseRevision = 1U,
                                       .revision = 2U};
    const auto deadbandSignatures =
        surfaceVolumetricTerrain::detail::computeLocalWaterFlowSolidStateSignatures(&deadbandRelief);
    const bool cellMarkedDrained =
        surfaceVolumetricTerrain::detail::isWaterFlowCellDrained(*deadbandDrawdownFlow, true, true, 0U);
    const std::int32_t brickOriginEast = static_cast<std::int32_t>(std::floor(floeChartMeters.x / 4.0)) * 4;
    const bool boundsOverlapDrained = surfaceVolumetricTerrain::detail::chartBoundsOverlapDrainedWaterFlowCells(
        *deadbandDrawdownFlow, explorer, testEarthRadiusMeters, {static_cast<double>(brickOriginEast), 0.0},
        {static_cast<double>(brickOriginEast + 4), 4.0});
    VolumetricTerrainBrickCache deadbandCache{16U};
    const VolumetricTerrainCacheRevision baseRevision = buildVolumetricTerrainCacheRevision(coastalBaseRelief, 1U);
    const VolumetricTerrainCacheRevision deadbandRevision = buildVolumetricTerrainCacheRevision(deadbandRelief, 1U);
    const VolumetricTerrainBrickKey coastalBrickKey{brickOriginEast, -4, 0, 4U, 0U};
    static_cast<void>(deadbandCache.acquireBrickSynchronously(explorer, *temperateCoastalPlanet, testEarthRadiusMeters,
                                                              baseRevision, coastalBrickKey, &coastalBaseRelief));
    bool deadbandFullClear = false;
    static_cast<void>(deadbandCache.synchronizeRevision(explorer, testEarthRadiusMeters, deadbandRevision,
                                                        &deadbandRelief, &deadbandFullClear));
    const bool drawdownDeadbandResolved = cellMarkedDrained && deadbandSignatures.drawdownSignature != 0U &&
                                          deadbandSignatures.seaIceWaveSignature == 0U && boundsOverlapDrained &&
                                          !deadbandFullClear &&
                                          deadbandCache.findResidentBrick(coastalBrickKey) == nullptr;

    if (!untouchedOceanAndSeaIcePreserved || !coastalFrontAndSolidificationParity || !outerBlendRingWaterPreserved ||
        !drawdownDeadbandResolved) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCoastalFlowParity: untouched=%d frontSolid=%d(deadThick=%.4f deadBed=%.2f) "
                     "outerRing=%d(colWater=%d colBed=%.2f planarWater=%d) deadband=%d(cell=%d sig=%llu evicted=%d)\n",
                     untouchedOceanAndSeaIcePreserved ? 1 : 0, coastalFrontAndSolidificationParity ? 1 : 0,
                     deadZoneThicknessMeters, deadZoneColumn.solidBedElevationMeters,
                     outerBlendRingWaterPreserved ? 1 : 0, outerRingColumn.hasWater ? 1 : 0,
                     outerRingColumn.solidBedElevationMeters,
                     outerRingPlanarSample.oceanSurfaceDecomposition.hasWater ? 1 : 0, drawdownDeadbandResolved ? 1 : 0,
                     cellMarkedDrained ? 1 : 0, static_cast<unsigned long long>(deadbandSignatures.drawdownSignature),
                     deadbandCache.findResidentBrick(coastalBrickKey) == nullptr ? 1 : 0);
        return false;
    }
    std::printf("[volumetric-terrain] coastal-flow-overlay-parity PASS\n");
    return true;
}

} // namespace derivean::engine::test::volumetricCoastalFlowParity
