#pragma once

#include "SurfaceLightingFixtures.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BlendHeightfieldChunkTransition.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/SampleDynamicChunkBaseCell.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyWaterPackingAndWallSuppressionUnitChecks() {
    using namespace render::world;
    using namespace engine::surfaceExplorer;

    // 1. Exhaustive bit-safety check across all (blue 0..255, red/green boundary channels, snowIceTag 0..7,
    // waterTag 0..3, continuousFlag false/true): strictly finite positive normal float with exponent in [64, 127]
    // (quantized) or [128, 191] (continuous), and snowIceTag=0, waterTag=0, continuous=false bit-identical to
    // 0x20000000U.
    constexpr std::array<std::uint32_t, 4U> channelBoundaryValues{0U, 1U, 127U, 255U};
    bool exhaustivePackingValid = true;
    for (int continuousIndex = 0; continuousIndex <= 1 && exhaustivePackingValid; ++continuousIndex) {
        const bool continuousFlag = continuousIndex != 0;
        for (std::uint32_t waterTag = 0U; waterTag < 4U && exhaustivePackingValid; ++waterTag) {
            const float waterFraction = static_cast<float>(waterTag) / 3.0f;
            for (std::uint32_t snowIceTag = 0U; snowIceTag < 8U && exhaustivePackingValid; ++snowIceTag) {
                const float snowIceCover = static_cast<float>(snowIceTag) / 7.0f;
                for (std::uint32_t blueChannel = 0U; blueChannel <= 255U && exhaustivePackingValid; ++blueChannel) {
                    const float blueLinear =
                        (static_cast<float>(blueChannel) / 255.0f) * (static_cast<float>(blueChannel) / 255.0f);
                    for (std::uint32_t redChannel : channelBoundaryValues) {
                        const float redLinear =
                            (static_cast<float>(redChannel) / 255.0f) * (static_cast<float>(redChannel) / 255.0f);
                        for (std::uint32_t greenChannel : channelBoundaryValues) {
                            const float greenLinear = (static_cast<float>(greenChannel) / 255.0f) *
                                                      (static_cast<float>(greenChannel) / 255.0f);
                            const float packed = packSurfaceMatteAlbedoToSafeFloat(
                                {redLinear, greenLinear, blueLinear}, waterFraction, continuousFlag, snowIceCover);
                            const std::uint32_t bits = std::bit_cast<std::uint32_t>(packed);
                            const std::uint32_t exponentBits = (bits >> 23U) & 255U;
                            const bool exponentInBounds = continuousFlag
                                                              ? (exponentBits >= 128U && exponentBits <= 191U)
                                                              : (exponentBits >= 64U && exponentBits <= 127U);
                            const bool bitIdenticalBaseline =
                                (waterTag != 0U || snowIceTag != 0U || continuousFlag) ||
                                bits == (0x20000000U | redChannel | (greenChannel << 8U) | (blueChannel << 16U));
                            if (!std::isfinite(packed) || !std::isnormal(packed) || !(packed > 0.0f) ||
                                !exponentInBounds || readPackedSurfaceLiquidWaterTag(packed) != waterTag ||
                                readPackedSurfaceSnowIceCoverTag(packed) != snowIceTag ||
                                isPackedSurfaceContinuousLiquidWaterMesh(packed) != continuousFlag ||
                                !bitIdenticalBaseline) {
                                exhaustivePackingValid = false;
                                break;
                            }
                        }
                    }
                }
            }
        }
    }

    const glm::vec3 sampleAlbedo{0.015f, 0.054f, 0.145f};
    const float dryPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 0.0f, false);
    const float defaultPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo);
    const float oneThirdPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 1.0f / 3.0f, false);
    const float twoThirdsPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 2.0f / 3.0f, false);
    const float openWaterPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 1.0f, true);
    const bool safeFloatValid =
        exhaustivePackingValid && dryPacked == defaultPacked && !isPackedSurfaceContinuousLiquidWaterMesh(dryPacked) &&
        !isPackedSurfaceContinuousLiquidWaterMesh(twoThirdsPacked) &&
        isPackedSurfaceContinuousLiquidWaterMesh(openWaterPacked) &&
        std::abs(unpackSurfaceLiquidWaterFractionFromSafeFloat(oneThirdPacked) - (1.0f / 3.0f)) < 1.0e-5f &&
        std::abs(unpackSurfaceLiquidWaterFractionFromSafeFloat(twoThirdsPacked) - (2.0f / 3.0f)) < 1.0e-5f &&
        std::abs(unpackSurfaceLiquidWaterFractionFromSafeFloat(openWaterPacked) - 1.0f) < 1.0e-5f &&
        glm::length(unpackSurfaceMatteAlbedoFromSafeFloat(openWaterPacked) - sampleAlbedo) < 0.004f;

    // 2. Breaking foam crest (breakingFoamFraction = 0.85) inside open ocean unpacks continuousWaterMesh == true and
    // liquidWaterFraction == 0.0f, and emits 0 interior vertical stair walls while identical dry rock emits walls.
    const OceanAndSeaIceSurfaceDecomposition openOceanDecomposition{
        .solidBedElevationMeters = -2.0,
        .effectiveWaterDepthMeters = 2.0,
        .seaIceBlendWeight = 0.0f,
        .hasWater = true,
    };
    const float breakingCrestWaterFraction =
        computeOceanDecompositionLiquidWaterFraction(openOceanDecomposition, 0.85f);
    const bool breakingCrestContinuous = computeOceanDecompositionContinuousWaterMeshFlag(openOceanDecomposition);
    const float breakingCrestPacked =
        packSurfaceMatteAlbedoToSafeFloat({0.55f, 0.55f, 0.55f}, breakingCrestWaterFraction, breakingCrestContinuous);
    const bool breakingFoamPackingValid = breakingCrestContinuous &&
                                          isPackedSurfaceContinuousLiquidWaterMesh(breakingCrestPacked) &&
                                          unpackSurfaceLiquidWaterFractionFromSafeFloat(breakingCrestPacked) == 0.0f;

    SampledChunkCells wavyWaterCells{};
    SampledChunkCells wavyRockCells{};
    SurfaceChunkContinuousGrid continuousGrid{};
    continuousGrid.spacingMeters = 0.25f;
    constexpr std::size_t side = cellsPerSurfaceChunkSide;
    for (std::size_t row = 0U; row < side; ++row) {
        for (std::size_t column = 0U; column < side; ++column) {
            const double waveElevation = 0.65 * std::sin(0.55 * static_cast<double>(column));
            const std::size_t index = row * side + column;
            const bool isBreakingCrest = waveElevation > 0.35;
            wavyWaterCells[index] = SampledSurfaceCell{
                .column = makeSurfaceVoxelColumn(waveElevation),
                .surfaceTemperatureKelvin = 300.0f,
                .matteAlbedoRgb = isBreakingCrest ? glm::vec3{0.55f, 0.55f, 0.55f} : sampleAlbedo,
                .packedMatteAlbedo = isBreakingCrest ? breakingCrestPacked : openWaterPacked,
            };
            wavyRockCells[index] = SampledSurfaceCell{
                .column = makeSurfaceVoxelColumn(waveElevation),
                .surfaceTemperatureKelvin = 300.0f,
                .matteAlbedoRgb = sampleAlbedo,
                .packedMatteAlbedo = dryPacked,
            };
        }
    }
    for (int row = -1; row <= static_cast<int>(side) + 1; ++row) {
        for (int column = -1; column <= static_cast<int>(side) + 1; ++column) {
            continuousGrid.writeCornerElevationMeters({column, row},
                                                      0.65f * std::sin(0.55f * static_cast<float>(column)));
        }
    }
    const std::array<SurfaceChunkBorderLine, 4U> emptyBorders{};
    CachedSurfaceChunkGeometry waterBaked{}, rockBaked{};
    const glm::vec4 chunk{0.0f, 0.0f, 4.0f, 0.0f};
    bakeSampledSurfaceChunk(waterBaked, chunk, wavyWaterCells, emptyBorders, 6'371'000.0, {}, &continuousGrid);
    bakeSampledSurfaceChunk(rockBaked, chunk, wavyRockCells, emptyBorders, 6'371'000.0, {}, &continuousGrid);

    // 3. Decoupled upward water-lip and downward solid-skirt walls at solid/floe-to-water boundaries across both
    // simple and stratigraphic/overhang wall paths:
    //   (a) equal topLayer (0 == 0) with continuous water +0.10 m,
    //   (b) crossing wave (c0 = +0.18 m, c1 = -0.06 m) with solidTop == waterTop (0, 0),
    //   (c) crossing wave (c0 = +0.18 m, c1 = -0.06 m) with solidTop < waterTop (0, 1).
    const auto verifyDecoupledBoundaryCase = [&](std::int32_t waterTopLayer, float firstCornerMeters,
                                                 float secondCornerMeters, bool addRockOverhangGap) -> bool {
        SampledChunkCells boundaryCells{};
        const float rockPacked = packSurfaceMatteAlbedoToSafeFloat({0.18f, 0.16f, 0.14f}, 0.0f, false);
        SurfaceVoxelColumn rockColumn = makeSurfaceVoxelColumn(0.0);
        if (addRockOverhangGap) {
            rockColumn.floorLayer = -4;
            rockColumn.ceilingLayer = -1;
        }
        const SurfaceVoxelColumn waterColumn{.topLayer = waterTopLayer};
        for (std::size_t row = 0U; row < side; ++row) {
            for (std::size_t column = 0U; column < side; ++column) {
                const bool isSolid = column < 8U;
                boundaryCells[row * side + column] = SampledSurfaceCell{
                    .column = isSolid ? rockColumn : waterColumn,
                    .surfaceTemperatureKelvin = 300.0f,
                    .matteAlbedoRgb = isSolid ? glm::vec3{0.18f, 0.16f, 0.14f} : sampleAlbedo,
                    .packedMatteAlbedo = isSolid ? rockPacked : openWaterPacked,
                };
            }
        }
        SurfaceChunkContinuousGrid boundaryGrid{};
        boundaryGrid.spacingMeters = 0.25f;
        for (int row = -1; row <= static_cast<int>(side) + 1; ++row) {
            const float rowElevation = (row % 2 == 0) ? firstCornerMeters : secondCornerMeters;
            for (int column = -1; column <= static_cast<int>(side) + 1; ++column) {
                boundaryGrid.writeCornerElevationMeters({column, row}, rowElevation);
            }
        }
        CachedSurfaceChunkGeometry bakedBoundary{};
        bakeSampledSurfaceChunk(bakedBoundary, chunk, boundaryCells, emptyBorders, 6'371'000.0, {}, &boundaryGrid);
        bool hasUpwardWaterLipWall = false;
        bool hasDownwardSolidSkirtWall = false;
        const std::size_t wallCount = bakedBoundary.wallWords.size() / surfaceWallDrawWords;
        for (std::size_t wallIndex = 0U; wallIndex < wallCount; ++wallIndex) {
            const glm::vec4& elevations = bakedBoundary.wallWords[wallIndex * surfaceWallDrawWords + 1U];
            const glm::vec4& attributes = bakedBoundary.wallWords[wallIndex * surfaceWallDrawWords + 2U];
            const bool isWaterWall = isPackedSurfaceContinuousLiquidWaterMesh(attributes.y);
            const float maximumUpper = std::max(elevations.z, elevations.w);
            const float minimumLower = std::min(elevations.x, elevations.y);
            if (isWaterWall && maximumUpper > 0.09f && minimumLower >= -1.0e-4f) {
                hasUpwardWaterLipWall = true;
            }
            if (!isWaterWall && maximumUpper <= 1.0e-4f && minimumLower <= -0.24f) {
                hasDownwardSolidSkirtWall = true;
            }
        }
        return hasUpwardWaterLipWall && hasDownwardSolidSkirtWall;
    };

    const bool boundaryWallsValid =
        verifyDecoupledBoundaryCase(0, 0.10f, 0.10f, false) && verifyDecoupledBoundaryCase(0, 0.10f, 0.10f, true) &&
        verifyDecoupledBoundaryCase(0, 0.18f, -0.06f, false) && verifyDecoupledBoundaryCase(0, 0.18f, -0.06f, true) &&
        verifyDecoupledBoundaryCase(1, 0.18f, -0.06f, false) && verifyDecoupledBoundaryCase(1, 0.18f, -0.06f, true);
    const bool wallsContractValid =
        breakingFoamPackingValid && waterBaked.wallWords.empty() && !rockBaked.wallWords.empty() && boundaryWallsValid;

    // 4. 19x19 padded SurfaceChunkContinuousGrid central-difference slope parity across shared edge x = 16 of (0,0,4)
    // vs x = 0 of (4,0,4) on curved wave z(x) = 0.25 * sin(1.5 * x) (< 1e-6), plus halo-tilt Uniform guard check.
    SurfaceChunkContinuousGrid leftWaveGrid{}, rightWaveGrid{};
    leftWaveGrid.spacingMeters = 0.25f;
    rightWaveGrid.spacingMeters = 0.25f;
    for (int row = -1; row <= static_cast<int>(side) + 1; ++row) {
        for (int column = -1; column <= static_cast<int>(side) + 1; ++column) {
            const float leftChartX = static_cast<float>(column) * 0.25f;
            const float rightChartX = 4.0f + static_cast<float>(column) * 0.25f;
            leftWaveGrid.writeCornerElevationMeters({column, row}, 0.25f * std::sin(1.5f * leftChartX));
            rightWaveGrid.writeCornerElevationMeters({column, row}, 0.25f * std::sin(1.5f * rightChartX));
        }
    }
    bool paddedSlopeParityValid = true;
    const float expectedCentralSlopeEast = (0.25f * std::sin(1.5f * 4.25f) - 0.25f * std::sin(1.5f * 3.75f)) / 0.5f;
    for (int row = 0; row <= static_cast<int>(side); ++row) {
        const glm::vec2 leftSlope = leftWaveGrid.evaluateCornerSlope({static_cast<int>(side), row});
        const glm::vec2 rightSlope = rightWaveGrid.evaluateCornerSlope({0, row});
        if (glm::length(leftSlope - rightSlope) >= 1.0e-6f ||
            std::abs(leftSlope.x - expectedCentralSlopeEast) >= 1.0e-6f) {
            paddedSlopeParityValid = false;
            break;
        }
    }
    SampledChunkCells flatInteriorWaterCells{};
    for (auto& cell : flatInteriorWaterCells) {
        cell = SampledSurfaceCell{
            .column = makeSurfaceVoxelColumn(0.0),
            .surfaceTemperatureKelvin = 300.0f,
            .matteAlbedoRgb = sampleAlbedo,
            .packedMatteAlbedo = openWaterPacked,
        };
    }
    SurfaceChunkContinuousGrid haloCurvedWaterGrid{};
    haloCurvedWaterGrid.spacingMeters = 0.25f;
    for (int row = 0; row <= static_cast<int>(side); ++row) {
        haloCurvedWaterGrid.writeCornerElevationMeters({static_cast<int>(side) + 1, row}, 0.15f);
    }
    CachedSurfaceChunkGeometry haloWaterBaked{};
    bakeSampledSurfaceChunk(haloWaterBaked, chunk, flatInteriorWaterCells, emptyBorders, 6'371'000.0, {},
                            &haloCurvedWaterGrid);
    const bool haloUniformGuardValid = haloWaterBaked.roofKind == SurfaceChunkRoofKind::Mixed &&
                                       haloWaterBaked.mixedRoofWords.size() == mixedSurfaceChunkDrawWords;

    // 5. planSurfaceChunkSampling on gently sloped non-crustal water (0.05 m slope across 4 m) returns std::nullopt.
    constexpr double unitCheckRadiusMeters = 6'371'000.0;
    const auto smallGrid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, unitCheckRadiusMeters);
    auto slopedWaterPlanetary = std::make_shared<PlanetarySurfaceRelief>();
    slopedWaterPlanetary->grid = smallGrid;
    slopedWaterPlanetary->referenceRadiusMeters = unitCheckRadiusMeters;
    slopedWaterPlanetary->interpolateDelaunay = true;
    slopedWaterPlanetary->usesCrustalSurfaceGrid = false;
    slopedWaterPlanetary->cellElevationsMeters.assign(smallGrid->totalCellCount, -2000.0);
    slopedWaterPlanetary->cellColumns.assign(smallGrid->totalCellCount, makeSurfaceVoxelColumn(-2000.0));
    slopedWaterPlanetary->cellSurfaceTemperaturesKelvin.assign(smallGrid->totalCellCount, 290.0f);
    slopedWaterPlanetary->cellMatteAlbedoRgb.assign(smallGrid->totalCellCount, {0.10f, 0.09f, 0.08f});
    slopedWaterPlanetary->hydrosphere.cellWaterDepthMeters.assign(smallGrid->totalCellCount, 2000.0f);
    slopedWaterPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.resize(smallGrid->totalCellCount, 0.0);
    // Assign a 0.0125 m/m east-west water-surface slope (~0.05 m over 4 m, well within one 0.25 m voxel band).
    for (std::size_t cellIndex = 0U; cellIndex < smallGrid->totalCellCount; ++cellIndex) {
        slopedWaterPlanetary->hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] =
            0.0125 * unitCheckRadiusMeters * smallGrid->cellDirections[cellIndex].coordinateX;
    }
    refreshPlanetarySurfaceReliefBounds(*slopedWaterPlanetary);
    SurfaceRelief slopedWaterRelief{};
    slopedWaterRelief.planetaryCells = slopedWaterPlanetary;
    const SurfaceExplorer waterExplorer = makeTestSurfaceExplorer(true, 2.0, 0.0, 0.0);
    const SurfaceChunkSampling slopedWaterPlan = planSurfaceChunkSampling(
        chunk, slopedWaterRelief, *slopedWaterPlanetary, waterExplorer, unitCheckRadiusMeters, true);
    const bool slopedWaterSamplingGuardValid = !slopedWaterPlan.uniformCell.has_value();

    // 6. Live bolide crater / seismic fissure over ocean clears oceanSurfaceDecomposition so liquidWaterFraction == 0
    // and continuousWaterMesh == false across both static and dynamic chunk samplers.
    auto flatOceanPlanetary = std::make_shared<PlanetarySurfaceRelief>(*slopedWaterPlanetary);
    std::fill(flatOceanPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.begin(),
              flatOceanPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.end(), 0.0);
    refreshPlanetarySurfaceReliefBounds(*flatOceanPlanetary);
    const glm::dvec3 chartCenterDirection =
        computeSurfaceChartDirection(waterExplorer, glm::dvec2{2.0, 2.0}, unitCheckRadiusMeters);
    const glm::dvec3 chartEastDirection =
        glm::normalize(computeSurfaceChartDirection(waterExplorer, glm::dvec2{3.0, 2.0}, unitCheckRadiusMeters) -
                       chartCenterDirection);
    const glm::dvec3 chartSouthDirection =
        glm::normalize(computeSurfaceChartDirection(waterExplorer, glm::dvec2{2.0, 3.0}, unitCheckRadiusMeters) -
                       chartCenterDirection);

    auto bolideLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>();
    bolideLedger->currentTimestamp = engine::surfaceBolides::ExactBolideTimestamp{100LL, 0.0};
    engine::surfaceBolides::PersistentBolideCraterEdit oceanCraterEdit{};
    oceanCraterEdit.crater.centerDirectionX = static_cast<float>(chartCenterDirection.x);
    oceanCraterEdit.crater.centerDirectionY = static_cast<float>(chartCenterDirection.y);
    oceanCraterEdit.crater.centerDirectionZ = static_cast<float>(chartCenterDirection.z);
    oceanCraterEdit.crater.rimRadiusMeters = 40.0f;
    oceanCraterEdit.crater.excavationDepthMeters = 8.0f;
    oceanCraterEdit.crater.rimHeightMeters = 2.0f;
    oceanCraterEdit.crater.impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi);
    oceanCraterEdit.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(oceanCraterEdit.crater);
    oceanCraterEdit.planetRadiusMeters = unitCheckRadiusMeters;
    oceanCraterEdit.surfaceGravityMetersPerSecondSquared = 9.80665;
    oceanCraterEdit.outerBoundingRadiusMeters = oceanCraterEdit.preparedGeometry.outerBoundingRadiusMeters;
    oceanCraterEdit.minimumNormalDot = -1.0;
    oceanCraterEdit.impactTimestamp = engine::surfaceBolides::ExactBolideTimestamp{0LL, 0.0};
    oceanCraterEdit.excavationDurationSeconds = 1.0;
    oceanCraterEdit.analyticalEjectaVolumeScale = 1.0;
    static_cast<void>(bolideLedger->craters.append(oceanCraterEdit));

    SurfaceRelief bolideOceanRelief{};
    bolideOceanRelief.planetaryCells = flatOceanPlanetary;
    bolideOceanRelief.liveBolideCraters = bolideLedger;
    const ChunkMagmaCrustContext emptyCrustContext{};
    std::uint32_t bolideStaticHint = invalidDelaunayTriangleHint;
    bool unusedAppliedCrust = false;
    const auto bolideStaticSample = sampleStaticPlanetaryDualStageWithMagmaCrust(
        bolideOceanRelief, *flatOceanPlanetary, chartCenterDirection, bolideStaticHint,
        PlanetaryCascadeEvaluationMode::StageCOnly, false, true, emptyCrustContext, 0.25, true, unusedAppliedCrust);
    LocalSurfaceFlowSnapshot minimalWaterFlow{};
    minimalWaterFlow.fluidKind = SurfaceFlowFluidKind::Water;
    minimalWaterFlow.centerDirectionUnit = chartCenterDirection;
    minimalWaterFlow.eastAxisUnit = chartEastDirection;
    minimalWaterFlow.southAxisUnit = chartSouthDirection;
    minimalWaterFlow.planetRadiusMeters = unitCheckRadiusMeters;
    minimalWaterFlow.gridSideCells = 4U;
    minimalWaterFlow.cellSpacingMeters = 2.0;
    minimalWaterFlow.halfExtentMeters = 4.0;
    minimalWaterFlow.hasActiveMobileFlow = true;
    minimalWaterFlow.surfaceElevationMeters.assign(16U, 0.0);
    minimalWaterFlow.mobileDepthMeters.assign(16U, 2.0f);
    minimalWaterFlow.temperatureKelvin.assign(16U, 290.0f);
    minimalWaterFlow.bulkTemperatureKelvin.assign(16U, 290.0f);
    minimalWaterFlow.liquidMassFraction.assign(16U, 1.0f);
    minimalWaterFlow.matteAlbedoRgb.assign(16U, sampleAlbedo);
    minimalWaterFlow.initialWaterMask.assign(16U, 1U);
    std::uint32_t bolideDynamicHint = invalidDelaunayTriangleHint;
    bool unusedDynamicBlended = false;
    double bolideDynamicElevation = 0.0;
    SampledSurfaceCell bolideDynamicCell{};
    DynamicFlowCellTemplate bolideDynamicTemplate{};
    sampleDynamicChunkBaseCell(bolideOceanRelief, flatOceanPlanetary.get(), minimalWaterFlow, waterExplorer,
                               unitCheckRadiusMeters, glm::dvec2{0.0, 0.0}, 0.25, glm::dvec2{8.0, 8.0}, true, false,
                               bolideDynamicHint, nullptr, nullptr, unusedDynamicBlended, bolideDynamicElevation,
                               bolideDynamicCell, bolideDynamicTemplate);

    auto seismicLedger = std::make_shared<engine::seismicMechanics::LiveSeismicLedger>();
    engine::seismicMechanics::PersistentSeismicFissureEdit oceanFissureEdit{};
    oceanFissureEdit.centerDirectionUnit = chartCenterDirection;
    oceanFissureEdit.strikeAxisUnit = chartEastDirection;
    oceanFissureEdit.crossAxisUnit = chartSouthDirection;
    oceanFissureEdit.boundingCenterDirection = {chartCenterDirection.x, chartCenterDirection.y, chartCenterDirection.z};
    oceanFissureEdit.planetRadiusMeters = unitCheckRadiusMeters;
    oceanFissureEdit.boundingRadiusMeters = 30.0;
    oceanFissureEdit.minimumNormalDot = -1.0;
    oceanFissureEdit.halfLengthMeters = 18.0;
    oceanFissureEdit.maximumHalfWidthMeters = 4.0;
    oceanFissureEdit.maximumDepthMeters = 3.0;
    oceanFissureEdit.roughnessSeed = 1U;
    static_cast<void>(seismicLedger->fissures.append(oceanFissureEdit));
    SurfaceRelief seismicOceanRelief{};
    seismicOceanRelief.planetaryCells = flatOceanPlanetary;
    seismicOceanRelief.liveSeismicEdits = seismicLedger;
    bool seismicOceanCleared = false;
    for (int stepIndex = -8; stepIndex <= 8; ++stepIndex) {
        const glm::dvec2 probeChart{2.0, 2.0 + 0.5 * static_cast<double>(stepIndex)};
        const glm::dvec3 probeDirection =
            computeSurfaceChartDirection(waterExplorer, probeChart, unitCheckRadiusMeters);
        std::uint32_t seismicStaticHint = invalidDelaunayTriangleHint;
        const auto seismicStaticSample = sampleStaticPlanetaryDualStageWithMagmaCrust(
            seismicOceanRelief, *flatOceanPlanetary, probeDirection, seismicStaticHint,
            PlanetaryCascadeEvaluationMode::StageCOnly, false, true, emptyCrustContext, 0.25, true, unusedAppliedCrust);
        if (seismicStaticSample.primaryElevationMeters < -0.2) {
            std::uint32_t seismicDynamicHint = invalidDelaunayTriangleHint;
            double seismicDynamicElevation = 0.0;
            SampledSurfaceCell seismicDynamicCell{};
            DynamicFlowCellTemplate seismicDynamicTemplate{};
            sampleDynamicChunkBaseCell(seismicOceanRelief, flatOceanPlanetary.get(), minimalWaterFlow, waterExplorer,
                                       unitCheckRadiusMeters, glm::dvec2{0.0, 0.0}, 0.25, probeChart / 0.25, true,
                                       false, seismicDynamicHint, nullptr, nullptr, unusedDynamicBlended,
                                       seismicDynamicElevation, seismicDynamicCell, seismicDynamicTemplate);
            seismicOceanCleared =
                computeSurfaceMaterialLiquidWaterFraction(seismicStaticSample.primary) == 0.0f &&
                !computeSurfaceMaterialContinuousWaterMeshFlag(seismicStaticSample.primary) &&
                unpackSurfaceLiquidWaterFractionFromSafeFloat(seismicDynamicCell.packedMatteAlbedo) == 0.0f &&
                !isPackedSurfaceContinuousLiquidWaterMesh(seismicDynamicCell.packedMatteAlbedo) &&
                !seismicDynamicTemplate.oceanSurfaceDecomposition.hasWater;
            break;
        }
    }
    const bool liveOverlayWaterClearingValid =
        computeSurfaceMaterialLiquidWaterFraction(bolideStaticSample.primary) == 0.0f &&
        !computeSurfaceMaterialContinuousWaterMeshFlag(bolideStaticSample.primary) &&
        unpackSurfaceLiquidWaterFractionFromSafeFloat(bolideDynamicCell.packedMatteAlbedo) == 0.0f &&
        !isPackedSurfaceContinuousLiquidWaterMesh(bolideDynamicCell.packedMatteAlbedo) &&
        !bolideDynamicTemplate.oceanSurfaceDecomposition.hasWater && seismicOceanCleared;

    // 7. Heightfield LOD transition blending smoothly interpolates BOTH linear RGB albedo and liquidWaterFraction.
    std::vector<glm::vec4> sourceHeightfield(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
    std::vector<glm::vec4> targetHeightfield(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
    constexpr std::size_t albedoWordOffset = 2U + heightfieldPaddedElevationWords + heightfieldVertexAttributeWords;
    sourceHeightfield[albedoWordOffset] = glm::vec4{dryPacked, dryPacked, dryPacked, dryPacked};
    targetHeightfield[albedoWordOffset] = glm::vec4{openWaterPacked, openWaterPacked, openWaterPacked, openWaterPacked};
    std::vector<glm::vec4> blendedHeightfield;
    blendHeightfieldRoofWords(sourceHeightfield, targetHeightfield, 0.34f, blendedHeightfield);
    const float blendedWaterAtOneThird =
        unpackSurfaceLiquidWaterFractionFromSafeFloat(blendedHeightfield[albedoWordOffset].x);
    const bool blendedContinuousAtOneThird =
        isPackedSurfaceContinuousLiquidWaterMesh(blendedHeightfield[albedoWordOffset].x);
    blendHeightfieldRoofWords(sourceHeightfield, targetHeightfield, 0.67f, blendedHeightfield);
    const float blendedWaterAtTwoThirds =
        unpackSurfaceLiquidWaterFractionFromSafeFloat(blendedHeightfield[albedoWordOffset].x);
    const bool blendedContinuousAtTwoThirds =
        isPackedSurfaceContinuousLiquidWaterMesh(blendedHeightfield[albedoWordOffset].x);
    const bool transitionBlendValid =
        std::abs(blendedWaterAtOneThird - (1.0f / 3.0f)) < 1.0e-5f && !blendedContinuousAtOneThird &&
        std::abs(blendedWaterAtTwoThirds - (2.0f / 3.0f)) < 1.0e-5f && blendedContinuousAtTwoThirds;

    std::printf("[surface-lighting] water-pack-walls safeFloat=%d walls=%d paddedSlope=%d haloGuard=%d "
                "slopedPlan=%d overlayClear=%d transitionBlend=%d waterWalls=%zu rockWalls=%zu\n",
                safeFloatValid ? 1 : 0, wallsContractValid ? 1 : 0, paddedSlopeParityValid ? 1 : 0,
                haloUniformGuardValid ? 1 : 0, slopedWaterSamplingGuardValid ? 1 : 0,
                liveOverlayWaterClearingValid ? 1 : 0, transitionBlendValid ? 1 : 0,
                waterBaked.wallWords.size() / surfaceWallDrawWords, rockBaked.wallWords.size() / surfaceWallDrawWords);
    return safeFloatValid && wallsContractValid && paddedSlopeParityValid && haloUniformGuardValid &&
           slopedWaterSamplingGuardValid && liveOverlayWaterClearingValid && transitionBlendValid;
}

[[nodiscard]] inline bool verifyOceanFresnelAndOvercastExposureContract(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::columnAtmosphere;
    constexpr double planetRadiusMeters = 6'371'000.0;

    const auto makeAtmosphere = [](double nitrogenBars, double carbonDioxideBars, double waterVaporBars,
                                   double surfaceTemperatureKelvin) noexcept {
        const double area = earthReferenceSurfaceAreaSquareMeters;
        const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
        const double massPerBar = standardAtmospherePascals * (area / gravity);
        PlanetAtmosphereState state{};
        state.atmosphericNitrogenMassKilograms = nitrogenBars * massPerBar;
        state.atmosphericCarbonDioxideMassKilograms = carbonDioxideBars * massPerBar;
        state.atmosphericWaterVaporMassKilograms = waterVaporBars * massPerBar;
        state.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
        refreshDerivedAtmosphereState(state, gravity, area, surfaceTemperatureKelvin, 0.08);
        return state;
    };

    const auto buildDeepOceanOrRockRelief = [&](bool asLiquidWater, std::uint64_t revision,
                                                float significantWaveHeightMeters = 0.0f,
                                                float peakWavePeriodSeconds = 0.0f, float waterDepthMeters = 2000.0f,
                                                glm::vec3 drySeabedAlbedoRgb = {0.10f, 0.09f, 0.08f},
                                                float seaIceFraction = 0.0f, float seaIceThicknessMeters = 0.0f) {
        const auto grid =
            derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
        const std::size_t cellCount = grid->totalCellCount;
        auto planetary = std::make_shared<PlanetarySurfaceRelief>();
        planetary->grid = grid;
        planetary->planetSeed = 42U;
        planetary->referenceRadiusMeters = planetRadiusMeters;
        const double bedElevationMeters = asLiquidWater ? -static_cast<double>(waterDepthMeters) : 0.0;
        planetary->cellElevationsMeters.assign(cellCount, bedElevationMeters);
        planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(bedElevationMeters));
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, seaIceFraction > 0.0f ? 269.0f : 300.0f);
        planetary->cellMatteAlbedoRgb.assign(
            cellCount,
            asLiquidWater ? drySeabedAlbedoRgb : evaluatePopeFryWaterAlbedoRgb(drySeabedAlbedoRgb, waterDepthMeters));
        if (asLiquidWater) {
            planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, waterDepthMeters);
            planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
            if (seaIceFraction > 0.0f && seaIceThicknessMeters > 0.0f) {
                planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, seaIceFraction);
                planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, seaIceThicknessMeters);
            }
            if (significantWaveHeightMeters > 0.0f && peakWavePeriodSeconds > 0.1f) {
                planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount,
                                                                                   significantWaveHeightMeters);
                planetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, peakWavePeriodSeconds);
                planetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, 1.0f);
                planetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, 0.0f);
                planetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, 0.0f);
            }
        }
        refreshPlanetarySurfaceReliefBounds(*planetary);
        SurfaceRelief relief{};
        relief.reference = makeSurfaceVoxelColumn(0.0);
        relief.planetaryCells = std::move(planetary);
        relief.sourceRunIdentity = 88U;
        relief.sourceMatterRevision = revision;
        relief.baseRevision = revision;
        relief.revision = revision;
        return relief;
    };

    const auto oceanRelief = buildDeepOceanOrRockRelief(true, 9101U);
    const auto matteRockControlRelief = buildDeepOceanOrRockRelief(false, 9102U);
    const auto farFieldWavyOceanRelief = buildDeepOceanOrRockRelief(true, 9103U, 2.2f, 8.0f);
    const auto shallowClearShelfRelief =
        buildDeepOceanOrRockRelief(true, 9104U, 0.0f, 0.0f, 2.0f, {0.42f, 0.36f, 0.28f});
    const auto polarSeaIceKeelRelief =
        buildDeepOceanOrRockRelief(true, 9105U, 0.0f, 0.0f, 2000.0f, {0.10f, 0.09f, 0.08f}, 0.55f, 2.5f);
    const PlanetAtmosphereState vacuumState{};
    const auto earthOneBarState = makeAtmosphere(0.79, 0.0004, 0.012, 288.0);
    const auto venus92BarState = makeAtmosphere(0.91, 86.0, 5.0, 460.0);
    const auto vacuumOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
        vacuumState, earthReferenceSurfaceGravityMetersPerSecondSquared, 0.0);
    auto clearEarthOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
        earthOneBarState, earthReferenceSurfaceGravityMetersPerSecondSquared, 288.0);
    clearEarthOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    clearEarthOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
    const auto venus92Optics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
        venus92BarState, earthReferenceSurfaceGravityMetersPerSecondSquared, 460.0);

    const auto renderOceanFrame =
        [&](const SurfaceExplorer& explorer, const SurfaceRelief& relief,
            const render::world::SpaceSkyLayout& skyLayout, const PlanetAtmosphereState& atmosphereState,
            const render::world::AtmosphericOpticalUniforms& optics, float& exposureScaleOut,
            render::world::SurfaceFlashlightMode flashlightMode = render::world::SurfaceFlashlightMode::Off) {
            constexpr std::uint32_t widthPixels = 320U;
            constexpr std::uint32_t heightPixels = 200U;
            SurfaceChunkStream stream{};
            updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
            render::world::PlanetSurfaceDrawOptions options{};
            options.daylightEnabled = true;
            options.flashlightMode = flashlightMode;
            options.exposureAdaptationDeltaSeconds = 0.0f;
            options.surfaceAtmosphericPressureScale =
                static_cast<float>(atmosphereState.surfacePressurePascals / standardAtmospherePascals);
            options.atmosphericScaleHeightMeters = static_cast<float>(atmosphereState.scaleHeightMeters);
            options.atmosphericOptics = optics;
            const auto view = readSurfaceExplorerView(explorer, planetRadiusMeters, &relief);
            const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
            exposureScaleOut = render::world::evaluatePlanetSurfaceCameraExposure(
                explorer, view, glm::cross(view.right, view.look), planetRadiusMeters,
                std::tan(31.0f * std::numbers::pi_v<float> / 180.0f), aspectRatio, skyLayout, &relief, options);
            SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
            auto image =
                readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                             [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                 return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer, stream,
                                                      planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                             });
            renderer.finishSubmission(static_cast<bool>(image));
            return image;
        };

    const auto daySun42Sky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.74, 0.67, 0.0}));
    const auto lowEastSun20Sky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.94, 0.34, 0.0}));
    const auto deepNightSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.0, -0.80, 0.60}));
    const auto moonlitEastNightSky = makeNightMoonSkyLayout(
        glm::normalize(glm::dvec3{0.92, 0.39, 0.0}), glm::normalize(glm::dvec3{-0.92, -0.39, 0.0}), 90'000'000.0);

    // Looking East (+X) across water toward horizon (Alt 2.0 m, pitch -0.06 rad places horizon ~row 91, water
    // 105..195).
    const auto grazingEastExplorer = makeTestSurfaceExplorer(true, 2.0, 0.5 * std::numbers::pi, -0.06);
    const auto grazingNorthExplorer = makeTestSurfaceExplorer(true, 2.0, 0.0, -0.06);
    const auto elevatedHorizonEastExplorer = makeTestSurfaceExplorer(true, 15.0, 0.5 * std::numbers::pi, -0.08);
    const auto steepNadirExplorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -1.25);
    const auto straightDownFlashlightExplorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -1.52);

    float exposureVenus92Ocean = 0.0f, exposureVenus92Rock = 0.0f, exposureVenus92Night = 0.0f;
    float exposureEarthAway = 0.0f, exposureEarthGlint = 0.0f, exposureEarthNadir = 0.0f, exposureVacuumRock = 0.0f;
    float exposureNightExtra = 0.0f;
    const auto venus92OceanFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, daySun42Sky, venus92BarState,
                                                    venus92Optics, exposureVenus92Ocean);
    const auto venus92MatteControlFrame = renderOceanFrame(grazingNorthExplorer, matteRockControlRelief, daySun42Sky,
                                                           venus92BarState, venus92Optics, exposureVenus92Rock);
    const auto venus92NightFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, deepNightSky, venus92BarState,
                                                    venus92Optics, exposureVenus92Night);
    const auto earth1BarMatteControlFrame =
        renderOceanFrame(grazingNorthExplorer, matteRockControlRelief, lowEastSun20Sky, earthOneBarState,
                         clearEarthOptics, exposureEarthAway);
    const auto earth1BarAwayFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, lowEastSun20Sky,
                                                     earthOneBarState, clearEarthOptics, exposureEarthAway);
    const auto earth1BarGlintFrame = renderOceanFrame(grazingEastExplorer, oceanRelief, lowEastSun20Sky,
                                                      earthOneBarState, clearEarthOptics, exposureEarthGlint);
    const auto earth1BarNadirFrame = renderOceanFrame(steepNadirExplorer, oceanRelief, lowEastSun20Sky,
                                                      earthOneBarState, clearEarthOptics, exposureEarthNadir);
    const auto vacuumRockAwayFrame = renderOceanFrame(grazingNorthExplorer, matteRockControlRelief, lowEastSun20Sky,
                                                      vacuumState, vacuumOptics, exposureVacuumRock);
    const auto vacuumRockSunwardFrame = renderOceanFrame(grazingEastExplorer, matteRockControlRelief, lowEastSun20Sky,
                                                         vacuumState, vacuumOptics, exposureVacuumRock);
    const auto nightFlashlightWaterFrame =
        renderOceanFrame(straightDownFlashlightExplorer, oceanRelief, deepNightSky, earthOneBarState, clearEarthOptics,
                         exposureNightExtra, render::world::SurfaceFlashlightMode::Pocket);
    const auto nightFlashlightMatteFrame =
        renderOceanFrame(straightDownFlashlightExplorer, matteRockControlRelief, deepNightSky, earthOneBarState,
                         clearEarthOptics, exposureNightExtra, render::world::SurfaceFlashlightMode::Pocket);
    const auto moonlessNightEarthFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, deepNightSky,
                                                          earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto moonlitAwayEarthFrame = renderOceanFrame(grazingNorthExplorer, oceanRelief, moonlitEastNightSky,
                                                        earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto moonlitGlintEarthFrame = renderOceanFrame(grazingEastExplorer, oceanRelief, moonlitEastNightSky,
                                                         earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto elevatedCalmHorizonFrame = renderOceanFrame(elevatedHorizonEastExplorer, oceanRelief, lowEastSun20Sky,
                                                           earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto elevatedWavyHorizonFrame =
        renderOceanFrame(elevatedHorizonEastExplorer, farFieldWavyOceanRelief, lowEastSun20Sky, earthOneBarState,
                         clearEarthOptics, exposureNightExtra);
    const auto shallowDayNadirFrame = renderOceanFrame(steepNadirExplorer, shallowClearShelfRelief, daySun42Sky,
                                                       earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto shallowGrazing75Frame =
        renderOceanFrame(makeTestSurfaceExplorer(true, 2.0, 0.0, -0.26), shallowClearShelfRelief, daySun42Sky,
                         earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto shallowGrazing80Frame =
        renderOceanFrame(makeTestSurfaceExplorer(true, 2.0, 0.0, -0.175), shallowClearShelfRelief, daySun42Sky,
                         earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto shallowGrazingSeamFrame =
        renderOceanFrame(makeTestSurfaceExplorer(true, 35.0, 0.0, -0.22), shallowClearShelfRelief, daySun42Sky,
                         earthOneBarState, clearEarthOptics, exposureNightExtra);
    const auto shallowVenus92Frame = renderOceanFrame(steepNadirExplorer, shallowClearShelfRelief, daySun42Sky,
                                                      venus92BarState, venus92Optics, exposureNightExtra);
    const auto deepDayNadirFrame = renderOceanFrame(steepNadirExplorer, oceanRelief, daySun42Sky, earthOneBarState,
                                                    clearEarthOptics, exposureNightExtra);
    const auto nightFlashlightShallowFrame =
        renderOceanFrame(straightDownFlashlightExplorer, shallowClearShelfRelief, deepNightSky, earthOneBarState,
                         clearEarthOptics, exposureNightExtra, render::world::SurfaceFlashlightMode::Flood);
    const auto nightFlashlightDeepFloodFrame =
        renderOceanFrame(straightDownFlashlightExplorer, oceanRelief, deepNightSky, earthOneBarState, clearEarthOptics,
                         exposureNightExtra, render::world::SurfaceFlashlightMode::Flood);
    const auto polarSeaIceFrame = renderOceanFrame(grazingNorthExplorer, polarSeaIceKeelRelief, daySun42Sky,
                                                   earthOneBarState, clearEarthOptics, exposureNightExtra);

    // Verify SDR fallback (no opaque copy extent, including non-flat atmospheric sky) and offset sub-viewport draw.
    bool sdrAndSubViewportDrawsSucceeded = true;
    double sdrSkyUpperLuminance = 0.0;
    double sdrSkyHorizonLuminance = 0.0;
    {
        SurfaceChunkStream subViewportStream{};
        updateSurfaceChunkStream(subViewportStream, steepNadirExplorer.chartMeters, steepNadirExplorer.altitudeMeters);
        render::world::PlanetSurfaceDrawOptions subViewportOptions{};
        subViewportOptions.daylightEnabled = true;
        subViewportOptions.exposureAdaptationDeltaSeconds = 0.0f;
        subViewportOptions.surfaceAtmosphericPressureScale = 1.0f;
        subViewportOptions.atmosphericScaleHeightMeters = static_cast<float>(earthOneBarState.scaleHeightMeters);
        subViewportOptions.atmosphericOptics = clearEarthOptics;
        subViewportOptions.depthTargetWidthPixels = 320U;
        subViewportOptions.depthTargetHeightPixels = 200U;
        subViewportOptions.viewport = SDL_Rect{40, 24, 160, 100};
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(320U, 200U);
        const auto subViewportFrame =
            readGpuImage(graphicsDevice, 320U, 200U, {0.0f, 0.0f, 0.0f, 1.0f},
                         [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                             return renderer.draw(commands, colorTarget, depthTarget, skyTextures, steepNadirExplorer,
                                                  subViewportStream, planetRadiusMeters, 1.6f, daySun42Sky,
                                                  &shallowClearShelfRelief, subViewportOptions);
                         });
        renderer.finishSubmission(static_cast<bool>(subViewportFrame));
        const double subViewportLuminance =
            subViewportFrame ? measureSurfacePatchColor(*subViewportFrame, 60, 44, 120, 60).meanLuminance : 0.0;
        // Exercise end-to-end SDR fallback when device depth extent is 0 (no prepareDepthTarget & no explicit extent),
        // covering both water rendering and a sky-visible pitch asserting non-flat zenith-to-horizon sky contrast.
        render::device::GraphicsDevice sdrDevice;
        render::world::PlanetSurfaceRenderer sdrRenderer;
        render::world::SpaceSkyTextures sdrSkyTextures;
        PresentedFrame::Surface sdrFrame{nullptr, SDL_DestroySurface};
        PresentedFrame::Surface sdrSkyFrame{nullptr, SDL_DestroySurface};
        if (sdrDevice.initialize(nullptr) && sdrRenderer.initialize(sdrDevice) &&
            sdrSkyTextures.initialize(sdrDevice)) {
            const SDL_GPUTextureCreateInfo standaloneDepthDescription{
                .type = SDL_GPU_TEXTURETYPE_2D,
                .format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
                .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
                .width = 160U,
                .height = 100U,
                .layer_count_or_depth = 1U,
                .num_levels = 1U,
                .sample_count = SDL_GPU_SAMPLECOUNT_1,
            };
            SDL_GPUTexture* standaloneDepth =
                SDL_CreateGPUTexture(sdrDevice.deviceHandle(), &standaloneDepthDescription);
            render::world::PlanetSurfaceDrawOptions sdrFallbackOptions = subViewportOptions;
            sdrFallbackOptions.depthTargetWidthPixels = 0U;
            sdrFallbackOptions.depthTargetHeightPixels = 0U;
            sdrFallbackOptions.viewport = std::nullopt;
            if (standaloneDepth != nullptr) {
                sdrFrame = readGpuImage(sdrDevice, 160U, 100U, {0.0f, 0.0f, 0.0f, 1.0f},
                                        [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                            return sdrRenderer.draw(
                                                commands, colorTarget, standaloneDepth, sdrSkyTextures,
                                                steepNadirExplorer, subViewportStream, planetRadiusMeters, 1.6f,
                                                daySun42Sky, &shallowClearShelfRelief, sdrFallbackOptions);
                                        });
                sdrRenderer.finishSubmission(static_cast<bool>(sdrFrame));
                const auto sdrSkyExplorer = makeTestSurfaceExplorer(true, 20.0, 0.0, 0.45);
                SurfaceChunkStream emptySdrSkyStream{};
                sdrSkyFrame =
                    readGpuImage(sdrDevice, 160U, 100U, {0.0f, 0.0f, 0.0f, 1.0f},
                                 [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                     return sdrRenderer.draw(commands, colorTarget, standaloneDepth, sdrSkyTextures,
                                                             sdrSkyExplorer, emptySdrSkyStream, planetRadiusMeters,
                                                             1.6f, daySun42Sky, nullptr, sdrFallbackOptions);
                                 });
                sdrRenderer.finishSubmission(static_cast<bool>(sdrSkyFrame));
                SDL_ReleaseGPUTexture(sdrDevice.deviceHandle(), standaloneDepth);
            }
        }
        sdrSkyTextures.release();
        sdrRenderer.release();
        sdrDevice.shutdown();
        bool sdrSkyContrastValid = false;
        if (sdrSkyFrame != nullptr) {
            const auto sdrSkyUpperPatch = measureSurfacePatchColor(*sdrSkyFrame, 40, 6, 80, 12);
            const auto sdrSkyHorizonPatch = measureSurfacePatchColor(*sdrSkyFrame, 40, 74, 80, 12);
            sdrSkyUpperLuminance = sdrSkyUpperPatch.meanLuminance;
            sdrSkyHorizonLuminance = sdrSkyHorizonPatch.meanLuminance;
            sdrSkyContrastValid = sdrSkyUpperPatch.meanLuminance > 30.0 &&
                                  sdrSkyUpperPatch.meanBlue > sdrSkyUpperPatch.meanRed * 1.15 &&
                                  sdrSkyHorizonPatch.meanLuminance > sdrSkyUpperPatch.meanLuminance + 15.0;
        }
        sdrAndSubViewportDrawsSucceeded = (subViewportFrame != nullptr) && (subViewportLuminance > 25.0) &&
                                          (sdrFrame != nullptr) && sdrSkyContrastValid;
    }
    if (!venus92OceanFrame || !venus92MatteControlFrame || !venus92NightFrame || !earth1BarMatteControlFrame ||
        !earth1BarAwayFrame || !earth1BarGlintFrame || !earth1BarNadirFrame || !vacuumRockAwayFrame ||
        !vacuumRockSunwardFrame || !nightFlashlightWaterFrame || !nightFlashlightMatteFrame ||
        !moonlessNightEarthFrame || !moonlitAwayEarthFrame || !moonlitGlintEarthFrame || !elevatedCalmHorizonFrame ||
        !elevatedWavyHorizonFrame || !shallowDayNadirFrame || !shallowGrazing75Frame || !shallowGrazing80Frame ||
        !shallowGrazingSeamFrame || !shallowVenus92Frame || !deepDayNadirFrame || !nightFlashlightShallowFrame ||
        !nightFlashlightDeepFloodFrame || !polarSeaIceFrame) {
        return false;
    }

    const auto measurePatchRowSlopeContrast = [](const SDL_Surface& surface, int startColumn, int startRow, int width,
                                                 int height) noexcept -> double {
        double gradientSum = 0.0;
        std::size_t sampleCount = 0U;
        const auto readPixelLuminance = [&](int column, int row) noexcept -> double {
            const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
            return 0.2126 * static_cast<double>(rowPixels[column * 3 + 0]) +
                   0.7152 * static_cast<double>(rowPixels[column * 3 + 1]) +
                   0.0722 * static_cast<double>(rowPixels[column * 3 + 2]);
        };
        const int endRow = std::min(startRow + height, surface.h - 1);
        const int endColumn = std::min(startColumn + width, surface.w - 1);
        for (int row = std::max(0, startRow); row < endRow; ++row) {
            for (int column = std::max(0, startColumn); column < endColumn; ++column) {
                const double center = readPixelLuminance(column, row);
                gradientSum += std::abs(readPixelLuminance(column + 1, row) - center) +
                               std::abs(readPixelLuminance(column, row + 1) - center);
                ++sampleCount;
            }
        }
        return sampleCount > 0U ? (gradientSum / static_cast<double>(sampleCount)) : 0.0;
    };
    const double calmFarHorizonContrast = measurePatchRowSlopeContrast(*elevatedCalmHorizonFrame, 96, 108, 128, 36);
    const double wavyFarHorizonContrast = measurePatchRowSlopeContrast(*elevatedWavyHorizonFrame, 96, 108, 128, 36);
    const auto shallowDayNadir = measureSurfacePatchColor(*shallowDayNadirFrame, 80, 80, 160, 60);
    const auto shallowGrazing75 = measureSurfacePatchColor(*shallowGrazing75Frame, 80, 120, 160, 48);
    const auto shallowGrazing80 = measureSurfacePatchColor(*shallowGrazing80Frame, 80, 120, 160, 48);
    const auto shallowGrazingSeam = measureSurfacePatchColor(*shallowGrazingSeamFrame, 80, 72, 160, 26);
    const auto shallowVenus92 = measureSurfacePatchColor(*shallowVenus92Frame, 80, 80, 160, 60);
    const auto deepDayNadir = measureSurfacePatchColor(*deepDayNadirFrame, 80, 80, 160, 60);
    const auto shallowFlashlightOffSpecular = measureSurfacePatchColor(*nightFlashlightShallowFrame, 120, 150, 80, 36);
    const auto deepFlashlightOffSpecular = measureSurfacePatchColor(*nightFlashlightDeepFloodFrame, 120, 150, 80, 36);
    const auto polarSeaIceSurface = measureSurfacePatchColor(*polarSeaIceFrame, 80, 118, 160, 62);

    const auto venus92HorizonWater = measureSurfacePatchColor(*venus92OceanFrame, 80, 104, 160, 26);
    const auto venus92ForegroundWater = measureSurfacePatchColor(*venus92OceanFrame, 80, 150, 160, 40);
    const auto venus92MatteRock = measureSurfacePatchColor(*venus92MatteControlFrame, 80, 150, 160, 40);
    const auto venus92NightWater = measureSurfacePatchColor(*venus92NightFrame, 80, 110, 160, 70);
    const auto earth1BarMatteGrazing = measureSurfacePatchColor(*earth1BarMatteControlFrame, 80, 108, 160, 40);
    const auto earth1BarGrazingWater = measureSurfacePatchColor(*earth1BarAwayFrame, 80, 108, 160, 40);
    const auto earth1BarGlintWater = measureSurfacePatchColor(*earth1BarGlintFrame, 110, 112, 100, 48);
    const auto earth1BarNadirWater = measureSurfacePatchColor(*earth1BarNadirFrame, 80, 80, 160, 60);
    const auto vacuumRockAway = measureSurfacePatchColor(*vacuumRockAwayFrame, 80, 130, 160, 50);
    const auto vacuumRockSunward = measureSurfacePatchColor(*vacuumRockSunwardFrame, 80, 130, 160, 50);
    const auto flashlightWaterHotspot = measureSurfacePatchColor(*nightFlashlightWaterFrame, 144, 84, 32, 32);
    const auto flashlightWaterOffSpecular = measureSurfacePatchColor(*nightFlashlightWaterFrame, 120, 150, 80, 36);
    const auto flashlightMatteCenter = measureSurfacePatchColor(*nightFlashlightMatteFrame, 144, 84, 32, 32);
    const auto moonlessNightWater = measureSurfacePatchColor(*moonlessNightEarthFrame, 80, 108, 160, 40);
    const auto moonlitAwayWater = measureSurfacePatchColor(*moonlitAwayEarthFrame, 80, 108, 160, 40);
    const auto moonlitGlintWater = measureSurfacePatchColor(*moonlitGlintEarthFrame, 110, 112, 100, 48);

    const bool venus92WarmAndVisible =
        exposureVenus92Ocean > 1.75f &&
        exposureVenus92Ocean <= render::world::maximumOvercastDaylightCameraExposureScale + 1.0e-4f &&
        venus92HorizonWater.meanLuminance > 38.0 && venus92ForegroundWater.meanLuminance > 9.0 &&
        venus92HorizonWater.meanLuminance > venus92ForegroundWater.meanLuminance + 8.0 &&
        venus92HorizonWater.meanRed > venus92HorizonWater.meanGreen &&
        venus92HorizonWater.meanGreen > venus92HorizonWater.meanBlue &&
        venus92ForegroundWater.meanLuminance > venus92MatteRock.meanLuminance + 6.0;
    const bool earth1BarBlueAndGlint =
        std::abs(exposureEarthAway - render::world::nominalCameraExposureScale) < 1.0e-4f &&
        std::abs(exposureEarthGlint - render::world::nominalCameraExposureScale) < 1.0e-4f &&
        earth1BarGrazingWater.meanLuminance > 18.0 &&
        earth1BarGrazingWater.meanLuminance > earth1BarMatteGrazing.meanLuminance + 15.0 &&
        earth1BarGrazingWater.meanBlue > earth1BarGrazingWater.meanRed * 1.15 &&
        earth1BarGrazingWater.meanLuminance > earth1BarNadirWater.meanLuminance + 10.0 &&
        earth1BarGlintWater.meanLuminance > earth1BarGrazingWater.meanLuminance + 25.0;
    const bool nightStaysDark = std::abs(exposureVenus92Night - render::world::nominalCameraExposureScale) < 1.0e-4f &&
                                venus92NightWater.meanLuminance < 8.0;
    const bool vacuumDryRockMatte =
        std::abs(exposureVacuumRock - render::world::nominalCameraExposureScale) < 1.0e-4f &&
        std::abs(vacuumRockSunward.meanLuminance - vacuumRockAway.meanLuminance) < 2.0;
    const bool flashlightWaterPhysical =
        flashlightWaterOffSpecular.meanBlue < 25.0 && flashlightWaterOffSpecular.meanLuminance < 15.0 &&
        flashlightWaterHotspot.meanLuminance > flashlightMatteCenter.meanLuminance + 25.0 &&
        flashlightWaterHotspot.meanLuminance > flashlightWaterOffSpecular.meanLuminance + 25.0;
    const bool moonlitOceanReflections = moonlitAwayWater.meanLuminance > moonlessNightWater.meanLuminance + 0.5 &&
                                         moonlitGlintWater.meanLuminance > moonlitAwayWater.meanLuminance + 8.0;
    const bool farFieldGpuWavesActive =
        wavyFarHorizonContrast > calmFarHorizonContrast * 2.2 && wavyFarHorizonContrast > 3.0;
    // Phase 2 true 3D transparent water: shallow 2 m sand shelf transmits turquoise seabed under Sun AND handheld
    // flashlight, stays continuous across 75-80 deg grazing angles and 92-bar thick atmospheres, while deep 2 km ocean
    // stays dark abyssal blue off-specular; polar sea ice renders cleanly over water without halo or normal corruption.
    const bool shallowTransparentSeabedVisible =
        shallowDayNadir.meanLuminance > deepDayNadir.meanLuminance + 25.0 &&
        shallowDayNadir.meanGreen > shallowDayNadir.meanRed + 15.0 &&
        std::abs(shallowGrazing75.meanLuminance - shallowGrazing80.meanLuminance) < 28.0 &&
        shallowGrazingSeam.meanGreen > shallowGrazingSeam.meanRed + 8.0 && shallowGrazingSeam.meanLuminance > 35.0 &&
        shallowVenus92.meanLuminance < 95.0 &&
        shallowFlashlightOffSpecular.meanLuminance > deepFlashlightOffSpecular.meanLuminance + 15.0 &&
        shallowFlashlightOffSpecular.meanGreen > shallowFlashlightOffSpecular.meanRed + 10.0 &&
        polarSeaIceSurface.meanLuminance > 15.0 && sdrAndSubViewportDrawsSucceeded;

    std::printf(
        "[surface-lighting] ocean-fresnel-exposure venus92Exp=%.3f venus92Hor=(%.1f,%.1f,%.1f L=%.1f) "
        "venus92Fg=(%.1f,%.1f,%.1f L=%.1f) matteRockFgL=%.1f | earth1BarExp=%.3f "
        "matteGrazingL=%.1f grazing=(%.1f,%.1f,%.1f L=%.1f) nadirL=%.1f glint=(%.1f,%.1f,%.1f L=%.1f) | "
        "nightExp=%.3f nightL=%.2f | vacRockAwayL=%.1f vacRockSunL=%.1f | "
        "flashlightHotL=%.1f flashlightOff=(%.1f,%.1f,%.1f L=%.1f) matteFlashL=%.1f | "
        "moonlessL=%.2f moonAwayL=%.2f moonGlintL=%.1f | farWaveContrast=%.2f calmContrast=%.2f | "
        "shallowNadir=(%.1f,%.1f,%.1f L=%.1f) shallow75L=%.1f shallow80L=%.1f shallowV92L=%.1f deepNadirL=%.1f "
        "shallowFlash=(%.1f,%.1f,%.1f L=%.1f) deepFlashL=%.1f polarIceL=%.1f sdrSubVp=%d "
        "sdrSky=(upperL=%.1f horL=%.1f)\n",
        exposureVenus92Ocean, venus92HorizonWater.meanRed, venus92HorizonWater.meanGreen, venus92HorizonWater.meanBlue,
        venus92HorizonWater.meanLuminance, venus92ForegroundWater.meanRed, venus92ForegroundWater.meanGreen,
        venus92ForegroundWater.meanBlue, venus92ForegroundWater.meanLuminance, venus92MatteRock.meanLuminance,
        exposureEarthAway, earth1BarMatteGrazing.meanLuminance, earth1BarGrazingWater.meanRed,
        earth1BarGrazingWater.meanGreen, earth1BarGrazingWater.meanBlue, earth1BarGrazingWater.meanLuminance,
        earth1BarNadirWater.meanLuminance, earth1BarGlintWater.meanRed, earth1BarGlintWater.meanGreen,
        earth1BarGlintWater.meanBlue, earth1BarGlintWater.meanLuminance, exposureVenus92Night,
        venus92NightWater.meanLuminance, vacuumRockAway.meanLuminance, vacuumRockSunward.meanLuminance,
        flashlightWaterHotspot.meanLuminance, flashlightWaterOffSpecular.meanRed, flashlightWaterOffSpecular.meanGreen,
        flashlightWaterOffSpecular.meanBlue, flashlightWaterOffSpecular.meanLuminance,
        flashlightMatteCenter.meanLuminance, moonlessNightWater.meanLuminance, moonlitAwayWater.meanLuminance,
        moonlitGlintWater.meanLuminance, wavyFarHorizonContrast, calmFarHorizonContrast, shallowDayNadir.meanRed,
        shallowDayNadir.meanGreen, shallowDayNadir.meanBlue, shallowDayNadir.meanLuminance,
        shallowGrazing75.meanLuminance, shallowGrazing80.meanLuminance, shallowVenus92.meanLuminance,
        deepDayNadir.meanLuminance, shallowFlashlightOffSpecular.meanRed, shallowFlashlightOffSpecular.meanGreen,
        shallowFlashlightOffSpecular.meanBlue, shallowFlashlightOffSpecular.meanLuminance,
        deepFlashlightOffSpecular.meanLuminance, polarSeaIceSurface.meanLuminance,
        sdrAndSubViewportDrawsSucceeded ? 1 : 0, sdrSkyUpperLuminance, sdrSkyHorizonLuminance);
    return verifyWaterPackingAndWallSuppressionUnitChecks() && venus92WarmAndVisible && earth1BarBlueAndGlint &&
           nightStaysDark && vacuumDryRockMatte && flashlightWaterPhysical && moonlitOceanReflections &&
           farFieldGpuWavesActive && shallowTransparentSeabedVisible;
}

} // namespace derivean::application::test
