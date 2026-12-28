#pragma once

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-clipmap/fn/EncodeHalfFloat.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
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
#include <glm/vec4.hpp>
#include <memory>

namespace derivean::application::test {

// Verifies P1/P2 coastal non-water SWE parity in @render:
// 1. Untouched temperate ocean inside a 128 m coastal non-water SWE disk emits Pass-2 translucent water words in both
//    bakeContinuousHeightfieldChunk and bakeDynamicFlowChunkFromBase (zero -64 m dry ocean hole).
// 2. Untouched polar consolidated sea ice inside the same 128 m disk stays on Pass-1 floating sea ice (> +0.05 m).
// 3. sampleSurfaceClipmapTexel preserves untouched ocean (0.0 m, zero emission), untouched polar sea ice (> +0.05 m,
//    bright albedo), and submerged outer 98..128 m ring water (0.0 m, zero emission) while writing emergent interior
//    flow elevation (+1.5 m) and Planck thermal emission.
[[nodiscard]] inline bool verifyCoastalNonWaterFlowRenderAndClipmapParity() {
    using namespace engine::surfaceExplorer;
    using namespace render::world;

    constexpr double radiusMeters = 6'371'000.0;
    SurfaceExplorer explorer = placeSurfaceExplorer(glm::dvec3{0.0, 1.0, 0.0});
    static_cast<void>(alignTerrainChart(explorer, radiusMeters));

    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    const std::size_t cellCount = grid->totalCellCount;

    const auto makeOceanPlanetary = [&](bool withSeaIce) {
        auto planetary = std::make_shared<PlanetarySurfaceRelief>();
        planetary->grid = grid;
        planetary->planetSeed = withSeaIce ? 79U : 78U;
        planetary->referenceRadiusMeters = radiusMeters;
        planetary->hasAuthoritativeSurfaceWater = true;
        planetary->hasAuthoritativeSeaIce = withSeaIce;
        planetary->cellElevationsMeters.assign(cellCount, -80.0);
        planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-80.0));
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, withSeaIce ? 252.0f : 288.0f);
        planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.34f, 0.30f, 0.25f});
        planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 80.0f);
        planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
        if (withSeaIce) {
            planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.99f);
            planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 2.4f);
        }
        refreshPlanetarySurfaceReliefBounds(*planetary);
        return planetary;
    };

    const auto temperateOceanPlanetary = makeOceanPlanetary(false);
    const auto polarSeaIcePlanetary = makeOceanPlanetary(true);

    auto coastalNonWaterFlow = std::make_shared<LocalSurfaceFlowSnapshot>();
    coastalNonWaterFlow->fluidKind = SurfaceFlowFluidKind::Magma;
    coastalNonWaterFlow->centerDirectionUnit = explorer.up;
    coastalNonWaterFlow->eastAxisUnit = explorer.east;
    coastalNonWaterFlow->southAxisUnit = explorer.south;
    coastalNonWaterFlow->planetRadiusMeters = radiusMeters;
    coastalNonWaterFlow->cellSpacingMeters = 2.0;
    coastalNonWaterFlow->halfExtentMeters = 128.0;
    coastalNonWaterFlow->edgeBlendMarginMeters = 30.0;
    coastalNonWaterFlow->minimumNormalDot = std::cos(192.0 / radiusMeters);
    coastalNonWaterFlow->gridSideCells = 128U;
    coastalNonWaterFlow->patchRevision = 1U;
    coastalNonWaterFlow->hasActiveMobileFlow = true;
    coastalNonWaterFlow->maximumElevationMeters = 1.5;
    constexpr std::size_t flowCells = 128U * 128U;
    coastalNonWaterFlow->surfaceElevationMeters.assign(flowCells, 0.0);
    coastalNonWaterFlow->temperatureKelvin.assign(flowCells, 288.0f);
    coastalNonWaterFlow->bulkTemperatureKelvin.assign(flowCells, 288.0f);
    coastalNonWaterFlow->liquidMassFraction.assign(flowCells, 0.0f);
    coastalNonWaterFlow->mobileDepthMeters.assign(flowCells, 0.0f);
    coastalNonWaterFlow->accretedBedThicknessMeters.assign(flowCells, 0.0f);
    coastalNonWaterFlow->matteAlbedoRgb.assign(flowCells, glm::vec3{0.02f, 0.05f, 0.10f});
    coastalNonWaterFlow->initialWaterMask.assign(flowCells, 0U);
    for (std::size_t row = 0U; row < 128U; ++row) {
        for (std::size_t column = 0U; column < 128U; ++column) {
            const double localEastMeters = -128.0 + (static_cast<double>(column) + 0.5) * 2.0;
            if (localEastMeters >= 0.0) {
                const std::size_t cellIndex = row * 128U + column;
                coastalNonWaterFlow->surfaceElevationMeters[cellIndex] = 1.5;
                coastalNonWaterFlow->temperatureKelvin[cellIndex] = 1'450.0f;
                coastalNonWaterFlow->bulkTemperatureKelvin[cellIndex] = 1'450.0f;
                coastalNonWaterFlow->liquidMassFraction[cellIndex] = 1.0f;
                coastalNonWaterFlow->mobileDepthMeters[cellIndex] = 1.5f;
                coastalNonWaterFlow->matteAlbedoRgb[cellIndex] = glm::vec3{0.06f, 0.05f, 0.04f};
            }
        }
    }

    const SurfaceRelief oceanFlowRelief{
        .planetaryCells = temperateOceanPlanetary,
        .localFlow = coastalNonWaterFlow,
        .baseRevision = 1U,
        .revision = 1U,
    };
    const SurfaceRelief polarFlowRelief{
        .planetaryCells = polarSeaIcePlanetary,
        .localFlow = coastalNonWaterFlow,
        .baseRevision = 1U,
        .revision = 1U,
    };

    // 1. Untouched ocean 4 m chunk at east = [-24, -20] inside the 128 m disk keeps Pass-2 water words in both paths.
    const glm::vec4 untouchedOceanChunk{-24.0f, 0.0f, 4.0f, 0.0f};
    CachedSurfaceChunkGeometry directBakedOceanChunk{};
    bakeContinuousHeightfieldChunk(directBakedOceanChunk, untouchedOceanChunk, invalidDelaunayTriangleHint,
                                   oceanFlowRelief, *temperateOceanPlanetary, explorer, radiusMeters, true, nullptr,
                                   true);
    CachedDynamicChunkBase dynamicOceanBase{};
    buildDynamicChunkBase(dynamicOceanBase, untouchedOceanChunk, oceanFlowRelief, temperateOceanPlanetary.get(),
                          *coastalNonWaterFlow, explorer, radiusMeters);
    CachedSurfaceChunkGeometry dynamicBakedOceanChunk{};
    bakeDynamicFlowChunkFromBase(dynamicBakedOceanChunk, dynamicOceanBase, oceanFlowRelief,
                                 temperateOceanPlanetary.get(), *coastalNonWaterFlow, explorer, radiusMeters, true,
                                 false);
    const bool untouchedOceanPassTwoWaterValid =
        !directBakedOceanChunk.waterSurfaceWords.empty() && !dynamicBakedOceanChunk.waterSurfaceWords.empty();

    // 2. Untouched polar sea-ice 4 m chunk inside the 128 m disk preserves Pass-1 floating sea ice (> +0.05 m).
    glm::dvec2 untouchedFloeChart{-24.0, 0.0};
    std::uint32_t probeHint = invalidDelaunayTriangleHint;
    for (int stepIndex = 0; stepIndex < 16; ++stepIndex) {
        const glm::dvec2 candidate{-24.0 - static_cast<double>(stepIndex) * 4.0, 0.0};
        double probeElevationMeters = 0.0;
        const auto probeSample = samplePlanetarySurfaceWithHint(
            *polarSeaIcePlanetary, computeSurfaceChartDirection(explorer, candidate, radiusMeters), probeHint,
            &probeElevationMeters);
        if (probeSample.oceanSurfaceDecomposition.hasWater &&
            probeSample.oceanSurfaceDecomposition.seaIceBlendWeight >= 0.50f && probeElevationMeters > 0.05) {
            untouchedFloeChart = candidate;
            break;
        }
    }
    const glm::vec4 untouchedPolarChunk{static_cast<float>(untouchedFloeChart.x), 0.0f, 4.0f, 0.0f};
    CachedSurfaceChunkGeometry polarChunkGeometry{};
    bakeContinuousHeightfieldChunk(polarChunkGeometry, untouchedPolarChunk, invalidDelaunayTriangleHint,
                                   polarFlowRelief, *polarSeaIcePlanetary, explorer, radiusMeters, true, nullptr, true);
    const bool polarChunkPreservedSeaIce =
        polarChunkGeometry.waterSurfaceWords.empty() && !polarChunkGeometry.heightfieldRoofWords.empty();

    // 3. sampleSurfaceClipmapTexel parity across untouched ocean, untouched polar sea ice, submerged 98..128 m ring,
    //    and emergent interior flow.
    const auto sampleClipmapPoint = [&](const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
                                        glm::dvec2 chartMeters, float& elevationOut, float& emissionRedOut,
                                        float& albedoBlueOut) noexcept {
        std::uint32_t clipmapHint = invalidDelaunayTriangleHint;
        std::array<std::uint16_t, 4U> halfs{};
        std::array<std::uint8_t, 4U> albedoBytes{};
        sampleSurfaceClipmapTexel(&relief, &planetary, coastalNonWaterFlow.get(), true, explorer, radiusMeters,
                                  chartMeters, 0.0, clipmapHint, halfs.data(), albedoBytes.data());
        elevationOut = core::decodeHalfBitsToSinglePrecision(halfs[0U]);
        emissionRedOut = core::decodeHalfBitsToSinglePrecision(halfs[1U]);
        const float blueNormalized = static_cast<float>(albedoBytes[2U]) / 255.0f;
        albedoBlueOut = blueNormalized * blueNormalized;
    };

    float untouchedOceanElevationMeters = 0.0f;
    float untouchedOceanEmissionRed = 0.0f;
    float untouchedOceanBlue = 0.0f;
    sampleClipmapPoint(oceanFlowRelief, *temperateOceanPlanetary, {-20.0, 0.0}, untouchedOceanElevationMeters,
                       untouchedOceanEmissionRed, untouchedOceanBlue);

    float untouchedPolarElevationMeters = 0.0f;
    float untouchedPolarEmissionRed = 0.0f;
    float untouchedPolarBlue = 0.0f;
    sampleClipmapPoint(polarFlowRelief, *polarSeaIcePlanetary, untouchedFloeChart, untouchedPolarElevationMeters,
                       untouchedPolarEmissionRed, untouchedPolarBlue);

    float outerRingElevationMeters = 0.0f;
    float outerRingEmissionRed = 0.0f;
    float outerRingBlue = 0.0f;
    sampleClipmapPoint(oceanFlowRelief, *temperateOceanPlanetary, {113.0, 0.0}, outerRingElevationMeters,
                       outerRingEmissionRed, outerRingBlue);

    float emergentFlowElevationMeters = 0.0f;
    float emergentFlowEmissionRed = 0.0f;
    float emergentFlowBlue = 0.0f;
    sampleClipmapPoint(oceanFlowRelief, *temperateOceanPlanetary, {20.0, 0.0}, emergentFlowElevationMeters,
                       emergentFlowEmissionRed, emergentFlowBlue);

    const bool clipmapParityValid =
        std::abs(untouchedOceanElevationMeters) < 0.02f && untouchedOceanEmissionRed == 0.0f &&
        untouchedPolarElevationMeters > 0.05f && untouchedPolarEmissionRed == 0.0f && untouchedPolarBlue > 0.35f &&
        std::abs(outerRingElevationMeters) < 0.02f && outerRingEmissionRed == 0.0f &&
        std::abs(emergentFlowElevationMeters - 1.5f) < 0.05f && emergentFlowEmissionRed > 0.0f;

    const bool passed = untouchedOceanPassTwoWaterValid && polarChunkPreservedSeaIce && clipmapParityValid;
    if (!passed) {
        std::fprintf(stderr,
                     "[FAIL] CoastalNonWaterFlowRenderParity: pass2Ocean=%d(direct=%zu dyn=%zu) polarIce=%d "
                     "clipmap=%d(oceanY=%.2f polarY=%.2f polarB=%.2f outerY=%.2f outerEmit=%.3f flowY=%.2f "
                     "flowEmit=%.3f)\n",
                     untouchedOceanPassTwoWaterValid ? 1 : 0, directBakedOceanChunk.waterSurfaceWords.size(),
                     dynamicBakedOceanChunk.waterSurfaceWords.size(), polarChunkPreservedSeaIce ? 1 : 0,
                     clipmapParityValid ? 1 : 0, untouchedOceanElevationMeters, untouchedPolarElevationMeters,
                     untouchedPolarBlue, outerRingElevationMeters, outerRingEmissionRed, emergentFlowElevationMeters,
                     emergentFlowEmissionRed);
        return false;
    }
    std::printf("[surface-lighting] coastal-nonwater-flow-parity PASS pass2Words=%zu polarY=%.2f m outerRingY=%.2f m "
                "emergentY=%.2f m\n",
                dynamicBakedOceanChunk.waterSurfaceWords.size(), untouchedPolarElevationMeters,
                outerRingElevationMeters, emergentFlowElevationMeters);
    return true;
}

} // namespace derivean::application::test
