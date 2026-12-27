// Cohesive SurfaceLightingClipmap live seismic fissure/rockfall invalidation, incandescent Planck thermal emission +
// extinction, polar sea-ice punch-through, and coastal SWE drawdown dry-bed parity test suite (272 lines).
#pragma once

#include "deposited-voxel-grid/fn/DepositedVoxelChartProjection.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-clipmap/fn/EncodeHalfFloat.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::application::test {

// Verifies SurfaceLightingClipmap live seismic edit revision tracking, fissure elevation carve, >1000 K emergent
// magma fissure thermal emission + extinction refresh, polar sea-ice fissure punch-through, Newmark rockfall carve
// updates, and coastal SWE drawdown dry-bed elevation + albedo preservation.
[[nodiscard]] inline bool verifySurfaceClipmapSeismicAndCoastalDrawdownParity() {
    using namespace engine::surfaceExplorer;
    using namespace engine::seismicMechanics;
    using namespace render::world;

    constexpr double radiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer(glm::dvec3{0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, radiusMeters));

    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    const std::size_t cellCount = grid->totalCellCount;

    // 1. Coastal SWE drawdown in sampleSurfaceClipmapTexel: writes solidBedElevationMeters (-1.5 m) and dryBedAlbedoRgb
    //    instead of drained SWE elevation (-2.0 m) and dark open-water RGB.
    auto coastalPlanetary = std::make_shared<PlanetarySurfaceRelief>();
    coastalPlanetary->grid = grid;
    coastalPlanetary->planetSeed = 77U;
    coastalPlanetary->referenceRadiusMeters = radiusMeters;
    coastalPlanetary->hasAuthoritativeSurfaceWater = true;
    const glm::vec3 brightDrySandAlbedoRgb{0.42f, 0.36f, 0.28f};
    coastalPlanetary->cellElevationsMeters.assign(cellCount, -1.5);
    coastalPlanetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-1.5));
    coastalPlanetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 286.0f);
    coastalPlanetary->cellMatteAlbedoRgb.assign(cellCount, brightDrySandAlbedoRgb);
    coastalPlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 1.5f);
    coastalPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    refreshPlanetarySurfaceReliefBounds(*coastalPlanetary);

    auto drawdownFlow = std::make_shared<LocalSurfaceFlowSnapshot>();
    drawdownFlow->fluidKind = SurfaceFlowFluidKind::Water;
    drawdownFlow->centerDirectionUnit = explorer.up;
    drawdownFlow->eastAxisUnit = explorer.east;
    drawdownFlow->southAxisUnit = explorer.south;
    drawdownFlow->planetRadiusMeters = radiusMeters;
    drawdownFlow->halfExtentMeters = 16.0;
    drawdownFlow->cellSpacingMeters = 2.0;
    drawdownFlow->edgeBlendMarginMeters = 2.0;
    drawdownFlow->minimumNormalDot = std::cos(32.0 / radiusMeters);
    drawdownFlow->gridSideCells = 16U;
    drawdownFlow->patchRevision = 1U;
    drawdownFlow->hasActiveMobileFlow = true;
    drawdownFlow->carriesObstacleAwareWaves = true;
    drawdownFlow->surfaceElevationMeters.assign(256U, -2.0);
    drawdownFlow->temperatureKelvin.assign(256U, 286.0f);
    drawdownFlow->liquidMassFraction.assign(256U, 1.0f);
    drawdownFlow->mobileDepthMeters.assign(256U, 0.0f);
    drawdownFlow->matteAlbedoRgb.assign(256U, glm::vec3{0.02f, 0.05f, 0.09f});
    drawdownFlow->initialWaterMask.assign(256U, 1U);
    drawdownFlow->waveExposureFraction.assign(256U, 0.0f);
    drawdownFlow->breakingFoamFraction.assign(256U, 0.0f);

    const SurfaceRelief coastalDrawdownRelief{
        .planetaryCells = coastalPlanetary, .localFlow = drawdownFlow, .baseRevision = 1U, .revision = 1U};
    std::uint32_t clipmapHint = invalidDelaunayTriangleHint;
    std::array<std::uint16_t, 4U> drawdownHalfs{};
    std::array<std::uint8_t, 4U> drawdownAlbedoBytes{};
    sampleSurfaceClipmapTexel(&coastalDrawdownRelief, coastalPlanetary.get(), drawdownFlow.get(), true, explorer,
                              radiusMeters, glm::dvec2{0.0, 0.0}, 0.0, clipmapHint, drawdownHalfs.data(),
                              drawdownAlbedoBytes.data());
    const float decodedDrawdownElevation = core::decodeHalfBitsToSinglePrecision(drawdownHalfs[0U]);
    const auto decodeAlbedoByte = [](std::uint8_t channelByte) noexcept {
        const float normalized = static_cast<float>(channelByte) / 255.0f;
        return normalized * normalized;
    };
    const glm::vec3 decodedDrawdownAlbedo{decodeAlbedoByte(drawdownAlbedoBytes[0U]),
                                          decodeAlbedoByte(drawdownAlbedoBytes[1U]),
                                          decodeAlbedoByte(drawdownAlbedoBytes[2U])};
    const bool coastalDrawdownClipmapValid = std::abs(decodedDrawdownElevation + 1.5f) < 0.02f &&
                                             glm::length(decodedDrawdownAlbedo - brightDrySandAlbedoRgb) < 0.03f;

    // 2. Polar sea-ice live seismic fissure punch-through in sampleSurfaceClipmapTexel.
    auto polarPlanetary = std::make_shared<PlanetarySurfaceRelief>(*coastalPlanetary);
    std::fill(polarPlanetary->cellElevationsMeters.begin(), polarPlanetary->cellElevationsMeters.end(), -80.0);
    std::fill(polarPlanetary->cellColumns.begin(), polarPlanetary->cellColumns.end(), makeSurfaceVoxelColumn(-80.0));
    std::fill(polarPlanetary->cellSurfaceTemperaturesKelvin.begin(),
              polarPlanetary->cellSurfaceTemperaturesKelvin.end(), 252.0f);
    std::fill(polarPlanetary->hydrosphere.cellWaterDepthMeters.begin(),
              polarPlanetary->hydrosphere.cellWaterDepthMeters.end(), 80.0f);
    polarPlanetary->hasAuthoritativeSeaIce = true;
    polarPlanetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.99f);
    polarPlanetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 2.4f);
    refreshPlanetarySurfaceReliefBounds(*polarPlanetary);

    const glm::dvec3 centerDirection = computeSurfaceChartDirection(explorer, {0.5, 0.5}, radiusMeters);
    auto makeFissureEdit = [&](bool incandescentMelt) {
        PersistentSeismicFissureEdit edit{};
        edit.eventIdentifier = 1U;
        edit.ruptureTimestamp = {1'000, 0.0};
        edit.centerDirectionUnit = centerDirection;
        edit.strikeAxisUnit = explorer.east;
        edit.crossAxisUnit = explorer.south;
        edit.boundingCenterDirection = {centerDirection.x, centerDirection.y, centerDirection.z};
        edit.planetRadiusMeters = radiusMeters;
        edit.boundingRadiusMeters = 24.0;
        edit.minimumNormalDot = std::cos(24.0 / radiusMeters);
        edit.halfLengthMeters = 14.0;
        edit.maximumHalfWidthMeters = 6.0;
        edit.maximumDepthMeters = 4.0;
        edit.roughnessSeed = 1U;
        edit.hasEmergentMelt = incandescentMelt;
        edit.emergentMeltInitialTemperatureKelvin = incandescentMelt ? 1'420.0 : 0.0;
        edit.emergentMeltFillDepthMeters = incandescentMelt ? 0.5 : 0.0;
        edit.ambientFloorTemperatureKelvin = 290.0;
        edit.radiativeCoolingRateCoefficient = 2.0e-12;
        return edit;
    };

    auto polarFissureLedger = std::make_shared<LiveSeismicLedger>();
    polarFissureLedger->ledgerRevision = 1U;
    polarFissureLedger->currentTimestamp = {1'001, 0.0};
    if (!polarFissureLedger->fissures.append(makeFissureEdit(false)).has_value()) {
        return false;
    }
    const SurfaceRelief polarSeismicRelief{
        .planetaryCells = polarPlanetary, .liveSeismicEdits = polarFissureLedger, .baseRevision = 1U, .revision = 1U};
    std::array<std::uint16_t, 4U> polarSeismicHalfs{};
    std::array<std::uint8_t, 4U> polarSeismicAlbedo{};
    sampleSurfaceClipmapTexel(&polarSeismicRelief, polarPlanetary.get(), nullptr, false, explorer, radiusMeters,
                              {0.5, 0.5}, 0.0, clipmapHint, polarSeismicHalfs.data(), polarSeismicAlbedo.data());
    const bool polarSeismicPunchValid = std::abs(core::decodeHalfBitsToSinglePrecision(polarSeismicHalfs[0U])) < 0.02f;

    // 3. updateSurfaceClipmapRings live seismic invalidation, incandescent >1000 K emission, steady zero-update,
    //    thermal extinction refresh, and Newmark rockfall carve elevation drop.
    auto dryPlateauPlanetary = std::make_shared<PlanetarySurfaceRelief>();
    dryPlateauPlanetary->grid = grid;
    dryPlateauPlanetary->planetSeed = 88U;
    dryPlateauPlanetary->referenceRadiusMeters = radiusMeters;
    dryPlateauPlanetary->cellElevationsMeters.assign(cellCount, 120.0);
    dryPlateauPlanetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(120.0));
    dryPlateauPlanetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 290.0f);
    dryPlateauPlanetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.20f, 0.18f, 0.16f});
    refreshPlanetarySurfaceReliefBounds(*dryPlateauPlanetary);

    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount> rings{};
    SurfaceClipmapTrackingState tracking{};
    SurfaceRelief dryRelief{.planetaryCells = dryPlateauPlanetary, .baseRevision = 1U, .revision = 1U};
    static_cast<void>(updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &dryRelief, nullptr));
    const auto readOriginElevationMeters = [&]() noexcept -> float {
        const auto& ringZero = rings[0U];
        return static_cast<float>(ringZero.baseElevationMeters) +
               core::decodeHalfBitsToSinglePrecision(ringZero.texelsHalfFloat[0U]);
    };
    const float baselineElevationMeters = readOriginElevationMeters();
    const bool baselineHadEmission = rings[0U].hasEmission;

    auto hotFissureLedger = std::make_shared<LiveSeismicLedger>();
    hotFissureLedger->ledgerRevision = 1U;
    hotFissureLedger->thermalBucketRevision = 1U;
    hotFissureLedger->currentTimestamp = {1'001, 0.0};
    if (!hotFissureLedger->fissures.append(makeFissureEdit(true)).has_value()) {
        return false;
    }
    dryRelief.liveSeismicEdits = hotFissureLedger;
    const auto ruptureUpdate = updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &dryRelief, nullptr);
    const float carvedElevationMeters = readOriginElevationMeters();
    const bool hotFissureHasEmission = rings[0U].hasEmission;
    const auto steadyUpdate = updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &dryRelief, nullptr);

    auto cooledFissureLedger = std::make_shared<LiveSeismicLedger>(*hotFissureLedger);
    cooledFissureLedger->thermalBucketRevision = 2U;
    cooledFissureLedger->currentTimestamp = {20'000, 0.0};
    dryRelief.liveSeismicEdits = cooledFissureLedger;
    const auto cooledUpdate = updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &dryRelief, nullptr);
    const bool cooledEmissionCleared = !rings[0U].hasEmission && rings[0U].texelsHalfFloat[1U] == 0U &&
                                       rings[0U].texelsHalfFloat[2U] == 0U && rings[0U].texelsHalfFloat[3U] == 0U;
    const auto postExtinctionUpdate =
        updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &dryRelief, nullptr);

    // 4. Newmark rockfall carve appended to LiveSeismicLedger (ledgerRevision bump) drops clipmap elevation.
    auto rockfallLedger = std::make_shared<LiveSeismicLedger>();
    rockfallLedger->ledgerRevision = 2U;
    rockfallLedger->currentTimestamp = {20'001, 0.0};
    PersistentRockfallCarveEdit rockfallCarve{};
    rockfallCarve.eventIdentifier = 2U;
    rockfallCarve.planetRadiusMeters = radiusMeters;
    rockfallCarve.maximumRemovedHeightMeters = 3.5f;
    rockfallCarve.chartUpUnit = explorer.up;
    rockfallCarve.chartEastUnit = explorer.east;
    rockfallCarve.chartSouthUnit = explorer.south;
    rockfallCarve.boundingCenterDirection = {explorer.up.x, explorer.up.y, explorer.up.z};
    rockfallCarve.boundingRadiusMeters = 8.0;
    rockfallCarve.minimumNormalDot = std::cos(8.0 / radiusMeters);
    rockfallCarve.minimumCellX = 6;
    rockfallCarve.maximumCellX = 10;
    rockfallCarve.minimumCellY = 6;
    rockfallCarve.maximumCellY = 10;
    rockfallCarve.cellHashSlots.assign(64U, engine::depositedVoxelGrid::invalidDepositedVoxelColumnIndex);
    for (std::int32_t cellY = 6; cellY <= 10; ++cellY) {
        for (std::int32_t cellX = 6; cellX <= 10; ++cellX) {
            const auto columnIndex = static_cast<std::uint32_t>(rockfallCarve.columns.size());
            rockfallCarve.columns.push_back(RockfallCarvedVoxelColumn{
                .cellX = cellX,
                .cellY = cellY,
                .removedHeightMeters = 3.5f,
                .exposedBedrockMatteAlbedoRgb = {0.14f, 0.13f, 0.12f},
            });
            std::size_t slot = static_cast<std::size_t>(engine::depositedVoxelGrid::hashDepositedVoxelCoordinateKey(
                                   engine::depositedVoxelGrid::packDepositedVoxelCoordinateKey(cellX, cellY))) &
                               63U;
            while (rockfallCarve.cellHashSlots[slot] != engine::depositedVoxelGrid::invalidDepositedVoxelColumnIndex) {
                slot = (slot + 1U) & 63U;
            }
            rockfallCarve.cellHashSlots[slot] = columnIndex;
        }
    }
    if (!rockfallLedger->rockfallCarves.append(std::move(rockfallCarve)).has_value()) {
        return false;
    }
    dryRelief.liveSeismicEdits = rockfallLedger;
    const auto rockfallUpdate = updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &dryRelief, nullptr);
    const float rockfallElevationMeters = readOriginElevationMeters();

    const bool seismicRingLifecycleValid =
        ruptureUpdate.updatedTexelCount > 0U && carvedElevationMeters < baselineElevationMeters - 1.5f &&
        !baselineHadEmission && hotFissureHasEmission && steadyUpdate.updatedTexelCount == 0U &&
        cooledUpdate.updatedTexelCount > 0U && cooledEmissionCleared && postExtinctionUpdate.updatedTexelCount == 0U &&
        rockfallUpdate.updatedTexelCount > 0U &&
        std::abs((baselineElevationMeters - rockfallElevationMeters) - 3.5f) < 0.15f;

    if (!coastalDrawdownClipmapValid || !polarSeismicPunchValid || !seismicRingLifecycleValid) {
        std::fprintf(
            stderr,
            "[FAIL] SurfaceClipmapSeismicAndDrawdown: drawdown=%d(elev=%.2f rgb=(%.2f,%.2f,%.2f)) "
            "polarPunch=%d seismicRing=%d(rupture=%zu steady=%zu cooled=%zu post=%zu elev=%.2f->%.2f emit=%d)\n",
            coastalDrawdownClipmapValid ? 1 : 0, decodedDrawdownElevation, decodedDrawdownAlbedo.r,
            decodedDrawdownAlbedo.g, decodedDrawdownAlbedo.b, polarSeismicPunchValid ? 1 : 0,
            seismicRingLifecycleValid ? 1 : 0, ruptureUpdate.updatedTexelCount, steadyUpdate.updatedTexelCount,
            cooledUpdate.updatedTexelCount, postExtinctionUpdate.updatedTexelCount, baselineElevationMeters,
            carvedElevationMeters, hotFissureHasEmission ? 1 : 0);
        return false;
    }
    std::printf("[surface-lighting] clipmap-seismic-drawdown PASS drawdownY=%.2f m carvedY=%.2f->%.2f m emit=1->0\n",
                decodedDrawdownElevation, baselineElevationMeters, carvedElevationMeters);
    return true;
}

} // namespace derivean::application::test
