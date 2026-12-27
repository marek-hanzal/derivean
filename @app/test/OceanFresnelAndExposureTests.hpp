// Cohesive ocean Fresnel reflection, live-overlay water/clipmap parity, and aerial exposure GPU test suite (984 lines).
#pragma once

#include "SurfaceClipmapSeismicAndDrawdownTests.hpp"
#include "SurfaceLightingFixtures.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackWaterSurfaceAttributes.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BlendHeightfieldChunkTransition.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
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

[[nodiscard]] inline bool verifyWaterPackingAndHeightfieldUnitChecks() {
    using namespace render::world;
    using namespace engine::surfaceExplorer;

    // 1. Exhaustive bit-safety check across all (blue 0..255, red/green boundary channels, snowIceTag 0..7,
    // waterTag 0..3): strictly finite positive normal float with exponent in [64, 127], and snowIceTag=0, waterTag=0
    // bit-identical to 0x20000000U | R | (G << 8) | (B << 16).
    constexpr std::array<std::uint32_t, 4U> channelBoundaryValues{0U, 1U, 127U, 255U};
    bool exhaustivePackingValid = true;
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
                        const float greenLinear =
                            (static_cast<float>(greenChannel) / 255.0f) * (static_cast<float>(greenChannel) / 255.0f);
                        const float packed = packSurfaceMatteAlbedoToSafeFloat({redLinear, greenLinear, blueLinear},
                                                                               waterFraction, snowIceCover);
                        const std::uint32_t bits = std::bit_cast<std::uint32_t>(packed);
                        const std::uint32_t exponentBits = (bits >> 23U) & 255U;
                        const bool exponentInBounds = exponentBits >= 64U && exponentBits <= 127U;
                        const bool bitIdenticalBaseline =
                            (waterTag != 0U || snowIceTag != 0U) ||
                            bits == (0x20000000U | redChannel | (greenChannel << 8U) | (blueChannel << 16U));
                        if (!std::isfinite(packed) || !std::isnormal(packed) || !(packed > 0.0f) || !exponentInBounds ||
                            readPackedSurfaceLiquidWaterTag(packed) != waterTag ||
                            readPackedSurfaceSnowIceCoverTag(packed) != snowIceTag || !bitIdenticalBaseline) {
                            exhaustivePackingValid = false;
                            break;
                        }
                    }
                }
            }
        }
    }

    const glm::vec3 sampleAlbedo{0.015f, 0.054f, 0.145f};
    const float dryPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 0.0f);
    const float defaultPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo);
    const float oneThirdPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 1.0f / 3.0f);
    const float twoThirdsPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 2.0f / 3.0f);
    const float openWaterPacked = packSurfaceMatteAlbedoToSafeFloat(sampleAlbedo, 1.0f);
    const bool safeFloatValid =
        exhaustivePackingValid && dryPacked == defaultPacked &&
        std::abs(unpackSurfaceLiquidWaterFractionFromSafeFloat(oneThirdPacked) - (1.0f / 3.0f)) < 1.0e-5f &&
        std::abs(unpackSurfaceLiquidWaterFractionFromSafeFloat(twoThirdsPacked) - (2.0f / 3.0f)) < 1.0e-5f &&
        std::abs(unpackSurfaceLiquidWaterFractionFromSafeFloat(openWaterPacked) - 1.0f) < 1.0e-5f &&
        glm::length(unpackSurfaceMatteAlbedoFromSafeFloat(openWaterPacked) - sampleAlbedo) < 0.004f;

    // 2. Breaking foam crest (breakingFoamFraction = 0.85) inside open ocean unpacks liquidWaterFraction == 0.0f.
    const OceanAndSeaIceSurfaceDecomposition openOceanDecomposition{
        .solidBedElevationMeters = -2.0,
        .effectiveWaterDepthMeters = 2.0,
        .seaIceBlendWeight = 0.0f,
        .hasWater = true,
    };
    const float breakingCrestWaterFraction =
        computeOceanDecompositionLiquidWaterFraction(openOceanDecomposition, 0.85f);
    const float breakingCrestPacked =
        packSurfaceMatteAlbedoToSafeFloat({0.55f, 0.55f, 0.55f}, breakingCrestWaterFraction);
    const bool breakingFoamPackingValid = unpackSurfaceLiquidWaterFractionFromSafeFloat(breakingCrestPacked) == 0.0f;

    // 3. planSurfaceChunkSampling on gently sloped non-crustal water (0.05 m slope across 4 m) returns std::nullopt.
    const glm::vec4 chunk{0.0f, 0.0f, 4.0f, 0.0f};
    constexpr double unitCheckRadiusMeters = 6'371'000.0;
    const auto smallGrid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, unitCheckRadiusMeters);
    auto slopedWaterPlanetary = std::make_shared<PlanetarySurfaceRelief>();
    slopedWaterPlanetary->grid = smallGrid;
    slopedWaterPlanetary->referenceRadiusMeters = unitCheckRadiusMeters;
    slopedWaterPlanetary->interpolateDelaunay = true;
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

    // 4. Submerged live bolide crater / seismic fissure over ocean preserves oceanSurfaceDecomposition and Pass-2
    // translucent water coverage (zero dry hole in rendered water mesh), while an emerging shoal crater rim clears
    // water cleanly across both static and dynamic continuous heightfield chunk samplers.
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
    if (!bolideLedger->craters.append(oceanCraterEdit).has_value()) {
        return false;
    }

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
    constexpr std::size_t centerVertexIndex = 8U * heightfieldVerticesPerSide + 8U;
    constexpr std::size_t heightfieldAlbedoBaseWord =
        2U + heightfieldPaddedElevationWords + heightfieldVertexAttributeWords;
    constexpr std::size_t waterAttributeBaseWord = 1U + heightfieldPaddedElevationWords;
    const auto readPackedScalar = [](const std::vector<glm::vec4>& words, std::size_t baseWord,
                                     std::size_t index) noexcept {
        return words[baseWord + index / 4U][static_cast<glm::length_t>(index % 4U)];
    };
    const auto verifyDynamicBakedCenterWet = [&](const CachedSurfaceChunkGeometry& baked) noexcept {
        if (baked.roofKind != SurfaceChunkRoofKind::Heightfield ||
            baked.heightfieldRoofWords.size() != heightfieldSurfaceChunkDrawWords ||
            baked.waterSurfaceWords.size() != waterSurfaceChunkDrawWords) {
            return false;
        }
        const float centerAlbedo =
            readPackedScalar(baked.heightfieldRoofWords, heightfieldAlbedoBaseWord, centerVertexIndex);
        if (unpackSurfaceLiquidWaterFractionFromSafeFloat(centerAlbedo) != 0.0f) {
            return false;
        }
        const float centerWaterAttribute =
            readPackedScalar(baked.waterSurfaceWords, waterAttributeBaseWord, centerVertexIndex);
        return unpackWaterSurfacePresenceWeight(centerWaterAttribute) > 0.95f &&
               unpackWaterSurfaceOpticalDepthHintMeters(centerWaterAttribute) > 10.0f;
    };
    const auto verifyDynamicBakedCenterDry = [&](const CachedSurfaceChunkGeometry& baked) noexcept {
        if (baked.roofKind != SurfaceChunkRoofKind::Heightfield ||
            baked.heightfieldRoofWords.size() != heightfieldSurfaceChunkDrawWords) {
            return false;
        }
        const float centerAlbedo =
            readPackedScalar(baked.heightfieldRoofWords, heightfieldAlbedoBaseWord, centerVertexIndex);
        if (unpackSurfaceLiquidWaterFractionFromSafeFloat(centerAlbedo) != 0.0f) {
            return false;
        }
        if (baked.waterSurfaceWords.empty()) {
            return true;
        }
        const float centerWaterAttribute =
            readPackedScalar(baked.waterSurfaceWords, waterAttributeBaseWord, centerVertexIndex);
        return unpackWaterSurfaceOpticalDepthHintMeters(centerWaterAttribute) == 0.0f;
    };

    CachedDynamicChunkBase bolideDynamicBase{};
    buildDynamicChunkBase(bolideDynamicBase, chunk, bolideOceanRelief, flatOceanPlanetary.get(), minimalWaterFlow,
                          waterExplorer, unitCheckRadiusMeters);
    CachedSurfaceChunkGeometry bolideDynamicBaked{};
    bakeDynamicFlowChunkFromBase(bolideDynamicBaked, bolideDynamicBase, bolideOceanRelief, flatOceanPlanetary.get(),
                                 minimalWaterFlow, waterExplorer, unitCheckRadiusMeters, true);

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
    if (!seismicLedger->fissures.append(oceanFissureEdit).has_value()) {
        return false;
    }
    SurfaceRelief seismicOceanRelief{};
    seismicOceanRelief.planetaryCells = flatOceanPlanetary;
    seismicOceanRelief.liveSeismicEdits = seismicLedger;
    bool seismicOceanPreserved = false;
    for (int stepIndex = -8; stepIndex <= 8; ++stepIndex) {
        const glm::dvec2 probeChart{2.0, 2.0 + 0.5 * static_cast<double>(stepIndex)};
        const glm::dvec3 probeDirection =
            computeSurfaceChartDirection(waterExplorer, probeChart, unitCheckRadiusMeters);
        std::uint32_t seismicStaticHint = invalidDelaunayTriangleHint;
        const auto seismicStaticSample = sampleStaticPlanetaryDualStageWithMagmaCrust(
            seismicOceanRelief, *flatOceanPlanetary, probeDirection, seismicStaticHint,
            PlanetaryCascadeEvaluationMode::StageCOnly, false, true, emptyCrustContext, 0.25, true, unusedAppliedCrust);
        if (seismicStaticSample.primary.oceanSurfaceDecomposition.solidBedElevationMeters < -2000.2) {
            const glm::vec4 probeChunk{static_cast<float>(probeChart.x - 2.0), static_cast<float>(probeChart.y - 2.0),
                                       4.0f, 0.0f};
            CachedDynamicChunkBase seismicDynamicBase{};
            buildDynamicChunkBase(seismicDynamicBase, probeChunk, seismicOceanRelief, flatOceanPlanetary.get(),
                                  minimalWaterFlow, waterExplorer, unitCheckRadiusMeters);
            CachedSurfaceChunkGeometry seismicDynamicBaked{};
            bakeDynamicFlowChunkFromBase(seismicDynamicBaked, seismicDynamicBase, seismicOceanRelief,
                                         flatOceanPlanetary.get(), minimalWaterFlow, waterExplorer,
                                         unitCheckRadiusMeters, true);
            seismicOceanPreserved = seismicStaticSample.primary.oceanSurfaceDecomposition.hasWater &&
                                    std::abs(seismicStaticSample.primaryElevationMeters) < 1.0e-6 &&
                                    computeSurfaceMaterialLiquidWaterFraction(seismicStaticSample.primary) == 1.0f &&
                                    seismicDynamicBase.continuousHeightfieldTemplates.empty() &&
                                    verifyDynamicBakedCenterWet(seismicDynamicBaked);
            break;
        }
    }

    // Verify shoal ocean (-0.6 m bed, 8 m bowl depth, +2.0 m rim uplift):
    // - Submerged bowl keeps Pass-2 transparent water at 0.0 m with deepened optical depth while lowering Pass-1 bed.
    // - Emerging rim clears Pass-2 water cleanly at the dry rim.
    auto shoalOceanPlanetary = std::make_shared<PlanetarySurfaceRelief>(*flatOceanPlanetary);
    std::fill(shoalOceanPlanetary->cellElevationsMeters.begin(), shoalOceanPlanetary->cellElevationsMeters.end(), -0.6);
    std::fill(shoalOceanPlanetary->cellColumns.begin(), shoalOceanPlanetary->cellColumns.end(),
              makeSurfaceVoxelColumn(-0.6));
    std::fill(shoalOceanPlanetary->hydrosphere.cellWaterDepthMeters.begin(),
              shoalOceanPlanetary->hydrosphere.cellWaterDepthMeters.end(), 0.6f);
    refreshPlanetarySurfaceReliefBounds(*shoalOceanPlanetary);
    SurfaceRelief shoalBolideRelief{};
    shoalBolideRelief.planetaryCells = shoalOceanPlanetary;
    shoalBolideRelief.liveBolideCraters = bolideLedger;
    std::uint32_t shoalBowlHint = invalidDelaunayTriangleHint;
    const auto shoalBowlStaticSample = sampleStaticPlanetaryDualStageWithMagmaCrust(
        shoalBolideRelief, *shoalOceanPlanetary, chartCenterDirection, shoalBowlHint,
        PlanetaryCascadeEvaluationMode::StageCOnly, false, true, emptyCrustContext, 0.25, true, unusedAppliedCrust);
    CachedDynamicChunkBase shoalBowlDynamicBase{};
    buildDynamicChunkBase(shoalBowlDynamicBase, chunk, shoalBolideRelief, shoalOceanPlanetary.get(), minimalWaterFlow,
                          waterExplorer, unitCheckRadiusMeters);
    CachedSurfaceChunkGeometry shoalBowlDynamicBaked{};
    bakeDynamicFlowChunkFromBase(shoalBowlDynamicBaked, shoalBowlDynamicBase, shoalBolideRelief,
                                 shoalOceanPlanetary.get(), minimalWaterFlow, waterExplorer, unitCheckRadiusMeters,
                                 true);
    constexpr std::size_t centerPaddedIndex = 9U * heightfieldPaddedVerticesPerSide + 9U;
    const bool shoalBowlTranslucentWaterValid =
        shoalBowlStaticSample.primary.oceanSurfaceDecomposition.hasWater &&
        std::abs(shoalBowlStaticSample.primaryElevationMeters) < 1.0e-6 &&
        shoalBowlStaticSample.primary.oceanSurfaceDecomposition.solidBedElevationMeters < -7.0 &&
        shoalBowlStaticSample.primary.oceanSurfaceDecomposition.effectiveWaterDepthMeters > 7.0 &&
        shoalBowlDynamicBaked.roofKind == SurfaceChunkRoofKind::Heightfield &&
        shoalBowlDynamicBaked.heightfieldRoofWords.size() == heightfieldSurfaceChunkDrawWords &&
        shoalBowlDynamicBaked.waterSurfaceWords.size() == waterSurfaceChunkDrawWords &&
        readPackedScalar(shoalBowlDynamicBaked.heightfieldRoofWords, 2U, centerPaddedIndex) < -7.0f &&
        std::abs(readPackedScalar(shoalBowlDynamicBaked.waterSurfaceWords, 1U, centerPaddedIndex)) < 0.05f &&
        unpackWaterSurfacePresenceWeight(readPackedScalar(shoalBowlDynamicBaked.waterSurfaceWords,
                                                          waterAttributeBaseWord, centerVertexIndex)) > 0.95f &&
        unpackWaterSurfaceOpticalDepthHintMeters(readPackedScalar(shoalBowlDynamicBaked.waterSurfaceWords,
                                                                  waterAttributeBaseWord, centerVertexIndex)) > 6.5f;

    const glm::dvec2 shoalRimChart{42.0, 2.0};
    const glm::dvec3 shoalRimDirection =
        computeSurfaceChartDirection(waterExplorer, shoalRimChart, unitCheckRadiusMeters);
    std::uint32_t shoalRimHint = invalidDelaunayTriangleHint;
    const auto shoalRimStaticSample = sampleStaticPlanetaryDualStageWithMagmaCrust(
        shoalBolideRelief, *shoalOceanPlanetary, shoalRimDirection, shoalRimHint,
        PlanetaryCascadeEvaluationMode::StageCOnly, false, true, emptyCrustContext, 0.25, true, unusedAppliedCrust);
    const glm::vec4 shoalRimChunk{static_cast<float>(shoalRimChart.x - 2.0), static_cast<float>(shoalRimChart.y - 2.0),
                                  4.0f, 0.0f};
    CachedDynamicChunkBase shoalRimDynamicBase{};
    buildDynamicChunkBase(shoalRimDynamicBase, shoalRimChunk, shoalBolideRelief, shoalOceanPlanetary.get(),
                          minimalWaterFlow, waterExplorer, unitCheckRadiusMeters);
    CachedSurfaceChunkGeometry shoalRimDynamicBaked{};
    bakeDynamicFlowChunkFromBase(shoalRimDynamicBaked, shoalRimDynamicBase, shoalBolideRelief,
                                 shoalOceanPlanetary.get(), minimalWaterFlow, waterExplorer, unitCheckRadiusMeters,
                                 true);

    // Verify adjacent two-chunk Pass-1 cohesion across a punched-through polar sea-ice fissure:
    // chunk A ([-2, 2] x [0, 4]) lies completely inside the punched fissure while adjacent chunk B ([2, 6] x [0, 4])
    // straddles into unedited polar sea ice. Preserving seaIceConcentrationFraction keeps BOTH on Pass 1 with 0.0 m
    // seam elevation (zero 64 m Pass-1/Pass-2 vertical tear).
    auto polarSeaIcePlanetary = std::make_shared<PlanetarySurfaceRelief>(*flatOceanPlanetary);
    std::fill(polarSeaIcePlanetary->cellElevationsMeters.begin(), polarSeaIcePlanetary->cellElevationsMeters.end(),
              -80.0);
    std::fill(polarSeaIcePlanetary->cellColumns.begin(), polarSeaIcePlanetary->cellColumns.end(),
              makeSurfaceVoxelColumn(-80.0));
    std::fill(polarSeaIcePlanetary->cellSurfaceTemperaturesKelvin.begin(),
              polarSeaIcePlanetary->cellSurfaceTemperaturesKelvin.end(), 252.0f);
    std::fill(polarSeaIcePlanetary->hydrosphere.cellWaterDepthMeters.begin(),
              polarSeaIcePlanetary->hydrosphere.cellWaterDepthMeters.end(), 80.0f);
    polarSeaIcePlanetary->hasAuthoritativeSeaIce = true;
    polarSeaIcePlanetary->hydrosphere.cellSurfaceIceFraction.assign(polarSeaIcePlanetary->grid->totalCellCount, 0.99f);
    polarSeaIcePlanetary->hydrosphere.cellSeaIceThicknessMeters.assign(polarSeaIcePlanetary->grid->totalCellCount,
                                                                       2.4f);
    refreshPlanetarySurfaceReliefBounds(*polarSeaIcePlanetary);

    const glm::dvec3 polarFissureCenter =
        computeSurfaceChartDirection(waterExplorer, glm::dvec2{0.0, 2.0}, unitCheckRadiusMeters);
    const glm::dvec3 polarFissureEast = glm::normalize(
        computeSurfaceChartDirection(waterExplorer, glm::dvec2{1.0, 2.0}, unitCheckRadiusMeters) - polarFissureCenter);
    const glm::dvec3 polarFissureSouth = glm::normalize(
        computeSurfaceChartDirection(waterExplorer, glm::dvec2{0.0, 3.0}, unitCheckRadiusMeters) - polarFissureCenter);
    auto polarFissureLedger = std::make_shared<engine::seismicMechanics::LiveSeismicLedger>();
    engine::seismicMechanics::PersistentSeismicFissureEdit polarFissureEdit{};
    polarFissureEdit.centerDirectionUnit = polarFissureCenter;
    polarFissureEdit.strikeAxisUnit = polarFissureEast;
    polarFissureEdit.crossAxisUnit = polarFissureSouth;
    polarFissureEdit.boundingCenterDirection = {polarFissureCenter.x, polarFissureCenter.y, polarFissureCenter.z};
    polarFissureEdit.planetRadiusMeters = unitCheckRadiusMeters;
    polarFissureEdit.boundingRadiusMeters = 20.0;
    polarFissureEdit.minimumNormalDot = -1.0;
    polarFissureEdit.halfLengthMeters = 6.0;
    polarFissureEdit.maximumHalfWidthMeters = 8.0;
    polarFissureEdit.maximumDepthMeters = 4.0;
    polarFissureEdit.roughnessSeed = 1U;
    if (!polarFissureLedger->fissures.append(polarFissureEdit).has_value()) {
        return false;
    }
    SurfaceRelief polarFissureRelief{};
    polarFissureRelief.planetaryCells = polarSeaIcePlanetary;
    polarFissureRelief.liveSeismicEdits = polarFissureLedger;

    CachedSurfaceChunkGeometry polarPunchedChunkA{};
    bakeContinuousHeightfieldChunk(polarPunchedChunkA, glm::vec4{-2.0f, 0.0f, 4.0f, 0.0f}, invalidDelaunayTriangleHint,
                                   polarFissureRelief, *polarSeaIcePlanetary, waterExplorer, unitCheckRadiusMeters,
                                   true, &emptyCrustContext, true);
    CachedSurfaceChunkGeometry polarStraddlingChunkB{};
    bakeContinuousHeightfieldChunk(polarStraddlingChunkB, glm::vec4{2.0f, 0.0f, 4.0f, 0.0f},
                                   invalidDelaunayTriangleHint, polarFissureRelief, *polarSeaIcePlanetary,
                                   waterExplorer, unitCheckRadiusMeters, true, &emptyCrustContext, true);
    bool polarAdjacentOpaquePassSeamValid =
        polarPunchedChunkA.roofKind == SurfaceChunkRoofKind::Heightfield &&
        polarStraddlingChunkB.roofKind == SurfaceChunkRoofKind::Heightfield &&
        polarPunchedChunkA.heightfieldRoofWords.size() == heightfieldSurfaceChunkDrawWords &&
        polarStraddlingChunkB.heightfieldRoofWords.size() == heightfieldSurfaceChunkDrawWords &&
        polarPunchedChunkA.waterSurfaceWords.empty() && polarStraddlingChunkB.waterSurfaceWords.empty() &&
        unpackSurfaceLiquidWaterFractionFromSafeFloat(readPackedScalar(
            polarPunchedChunkA.heightfieldRoofWords, heightfieldAlbedoBaseWord, centerVertexIndex)) == 1.0f;
    for (std::size_t seamRow = 0U; seamRow < heightfieldVerticesPerSide && polarAdjacentOpaquePassSeamValid;
         ++seamRow) {
        const std::size_t paddedRow = seamRow + 1U;
        const float eastBorderElevationA =
            readPackedScalar(polarPunchedChunkA.heightfieldRoofWords, 2U,
                             paddedRow * heightfieldPaddedVerticesPerSide + heightfieldVerticesPerSide);
        const float westBorderElevationB = readPackedScalar(polarStraddlingChunkB.heightfieldRoofWords, 2U,
                                                            paddedRow * heightfieldPaddedVerticesPerSide + 1U);
        if (std::abs(eastBorderElevationA) > 1.0e-3f || std::abs(westBorderElevationB) > 1.0e-3f ||
            std::abs(eastBorderElevationA - westBorderElevationB) > 1.0e-4f) {
            polarAdjacentOpaquePassSeamValid = false;
        }
    }

    // Verify far-field clipmap sampling over -2000 m ocean keeps decoded elevation at 0.0 m on both submerged crater
    // bowl and submerged crater rim (zero -8 m hole or +2 m phantom island), while emerging cleanly on a -0.6 m shoal.
    std::uint32_t clipmapHint = invalidDelaunayTriangleHint;
    std::array<std::uint16_t, 4U> deepCenterHalfs{};
    std::array<std::uint8_t, 4U> deepCenterAlbedo{};
    sampleSurfaceClipmapTexel(&bolideOceanRelief, flatOceanPlanetary.get(), nullptr, false, waterExplorer,
                              unitCheckRadiusMeters, glm::dvec2{2.0, 2.0}, 0.0, clipmapHint, deepCenterHalfs.data(),
                              deepCenterAlbedo.data());
    std::array<std::uint16_t, 4U> deepRimHalfs{};
    std::array<std::uint8_t, 4U> deepRimAlbedo{};
    sampleSurfaceClipmapTexel(&bolideOceanRelief, flatOceanPlanetary.get(), nullptr, false, waterExplorer,
                              unitCheckRadiusMeters, shoalRimChart, 0.0, clipmapHint, deepRimHalfs.data(),
                              deepRimAlbedo.data());
    std::array<std::uint16_t, 4U> shoalBowlClipmapHalfs{};
    std::array<std::uint8_t, 4U> shoalBowlClipmapAlbedo{};
    sampleSurfaceClipmapTexel(&shoalBolideRelief, shoalOceanPlanetary.get(), nullptr, false, waterExplorer,
                              unitCheckRadiusMeters, glm::dvec2{2.0, 2.0}, 0.0, clipmapHint,
                              shoalBowlClipmapHalfs.data(), shoalBowlClipmapAlbedo.data());
    std::array<std::uint16_t, 4U> shoalRimClipmapHalfs{};
    std::array<std::uint8_t, 4U> shoalRimClipmapAlbedo{};
    sampleSurfaceClipmapTexel(&shoalBolideRelief, shoalOceanPlanetary.get(), nullptr, false, waterExplorer,
                              unitCheckRadiusMeters, shoalRimChart, 0.0, clipmapHint, shoalRimClipmapHalfs.data(),
                              shoalRimClipmapAlbedo.data());

    // Verify already-wet ocean and floating sea ice with an active +0.50 m SWE wave update liquidWaveDisplacementMeters
    // consistently before live bolide ledger edits: open ocean stays at equilibrium 0.0 m while floating sea ice riding
    // the +0.50 m wave punches through to +0.50 m liquid waterline under a 0.45 m crater excavation.
    auto clipmapWaveFlow = std::make_shared<LocalSurfaceFlowSnapshot>();
    clipmapWaveFlow->fluidKind = SurfaceFlowFluidKind::Water;
    clipmapWaveFlow->centerDirectionUnit = waterExplorer.up;
    clipmapWaveFlow->eastAxisUnit = waterExplorer.east;
    clipmapWaveFlow->southAxisUnit = waterExplorer.south;
    clipmapWaveFlow->planetRadiusMeters = unitCheckRadiusMeters;
    clipmapWaveFlow->halfExtentMeters = 16.0;
    clipmapWaveFlow->cellSpacingMeters = 2.0;
    clipmapWaveFlow->edgeBlendMarginMeters = 2.0;
    clipmapWaveFlow->minimumNormalDot = std::cos(32.0 / unitCheckRadiusMeters);
    clipmapWaveFlow->gridSideCells = 16U;
    clipmapWaveFlow->patchRevision = 1U;
    clipmapWaveFlow->hasActiveMobileFlow = true;
    clipmapWaveFlow->carriesObstacleAwareWaves = true;
    clipmapWaveFlow->surfaceElevationMeters.assign(256U, 0.50);
    clipmapWaveFlow->temperatureKelvin.assign(256U, 252.0f);
    clipmapWaveFlow->liquidMassFraction.assign(256U, 1.0f);
    clipmapWaveFlow->mobileDepthMeters.assign(256U, 80.5f);
    clipmapWaveFlow->matteAlbedoRgb.assign(256U, glm::vec3{0.02f, 0.05f, 0.09f});
    clipmapWaveFlow->initialWaterMask.assign(256U, 1U);
    clipmapWaveFlow->waveExposureFraction.assign(256U, 0.0f);
    clipmapWaveFlow->breakingFoamFraction.assign(256U, 0.0f);
    auto polarWaveCraterLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>();
    polarWaveCraterLedger->ledgerRevision = 1U;
    engine::surfaceBolides::PersistentBolideCraterEdit polarWaveCrater{};
    const glm::dvec3 waveCraterCenter =
        computeSurfaceChartDirection(waterExplorer, glm::dvec2{0.0, 0.0}, unitCheckRadiusMeters);
    polarWaveCrater.crater.centerDirectionX = static_cast<float>(waveCraterCenter.x);
    polarWaveCrater.crater.centerDirectionY = static_cast<float>(waveCraterCenter.y);
    polarWaveCrater.crater.centerDirectionZ = static_cast<float>(waveCraterCenter.z);
    polarWaveCrater.crater.rimRadiusMeters = 6.0f;
    polarWaveCrater.crater.excavationDepthMeters = 0.45f;
    polarWaveCrater.crater.rimHeightMeters = 0.10f;
    polarWaveCrater.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(polarWaveCrater.crater);
    polarWaveCrater.planetRadiusMeters = unitCheckRadiusMeters;
    polarWaveCrater.outerBoundingRadiusMeters = 15.0;
    polarWaveCrater.minimumNormalDot = std::cos(15.0 / unitCheckRadiusMeters);
    polarWaveCrater.peakShockFloorTemperatureKelvin = 252.0;
    polarWaveCrater.ambientFloorTemperatureKelvin = 252.0;
    if (!polarWaveCraterLedger->craters.append(polarWaveCrater).has_value()) {
        return false;
    }
    const SurfaceRelief polarWaveCraterRelief{
        .planetaryCells = polarSeaIcePlanetary,
        .localFlow = clipmapWaveFlow,
        .liveBolideCraters = polarWaveCraterLedger,
    };
    const SurfaceRelief openOceanWaveCraterRelief{
        .planetaryCells = flatOceanPlanetary,
        .localFlow = clipmapWaveFlow,
        .liveBolideCraters = polarWaveCraterLedger,
    };
    std::array<std::uint16_t, 4U> polarWavePunchedHalfs{};
    std::array<std::uint8_t, 4U> polarWavePunchedAlbedo{};
    sampleSurfaceClipmapTexel(&polarWaveCraterRelief, polarSeaIcePlanetary.get(), clipmapWaveFlow.get(), true,
                              waterExplorer, unitCheckRadiusMeters, glm::dvec2{0.0, 0.0}, 0.0, clipmapHint,
                              polarWavePunchedHalfs.data(), polarWavePunchedAlbedo.data());
    std::array<std::uint16_t, 4U> openOceanWaveCraterHalfs{};
    std::array<std::uint8_t, 4U> openOceanWaveCraterAlbedo{};
    sampleSurfaceClipmapTexel(&openOceanWaveCraterRelief, flatOceanPlanetary.get(), clipmapWaveFlow.get(), true,
                              waterExplorer, unitCheckRadiusMeters, glm::dvec2{0.0, 0.0}, 0.0, clipmapHint,
                              openOceanWaveCraterHalfs.data(), openOceanWaveCraterAlbedo.data());
    const float polarWavePunchedElevation = core::decodeHalfBitsToSinglePrecision(polarWavePunchedHalfs[0U]);
    const float openOceanWaveCraterElevation = core::decodeHalfBitsToSinglePrecision(openOceanWaveCraterHalfs[0U]);
    const bool clipmapSubmergedWaterValid =
        std::abs(core::decodeHalfBitsToSinglePrecision(deepCenterHalfs[0U])) < 1.0e-3f &&
        std::abs(core::decodeHalfBitsToSinglePrecision(deepRimHalfs[0U])) < 1.0e-3f &&
        std::abs(core::decodeHalfBitsToSinglePrecision(shoalBowlClipmapHalfs[0U])) < 1.0e-3f &&
        core::decodeHalfBitsToSinglePrecision(shoalRimClipmapHalfs[0U]) > 0.5f &&
        std::abs(polarWavePunchedElevation - 0.50f) < 0.02f && std::abs(openOceanWaveCraterElevation) < 1.0e-3f;

    const bool liveOverlayWaterClearingValid =
        bolideStaticSample.primary.oceanSurfaceDecomposition.hasWater &&
        std::abs(bolideStaticSample.primaryElevationMeters) < 1.0e-6 &&
        bolideStaticSample.primary.oceanSurfaceDecomposition.solidBedElevationMeters < -2004.0 &&
        computeSurfaceMaterialLiquidWaterFraction(bolideStaticSample.primary) == 1.0f &&
        bolideDynamicBase.continuousHeightfieldTemplates.empty() && verifyDynamicBakedCenterWet(bolideDynamicBaked) &&
        seismicOceanPreserved && shoalBowlTranslucentWaterValid && polarAdjacentOpaquePassSeamValid &&
        clipmapSubmergedWaterValid && !shoalRimStaticSample.primary.oceanSurfaceDecomposition.hasWater &&
        shoalRimStaticSample.primaryElevationMeters > 0.5 &&
        computeSurfaceMaterialLiquidWaterFraction(shoalRimStaticSample.primary) == 0.0f &&
        verifyDynamicBakedCenterDry(shoalRimDynamicBaked);

    // 5. Heightfield LOD transition blending smoothly interpolates BOTH linear RGB albedo and liquidWaterFraction.
    std::vector<glm::vec4> sourceHeightfield(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
    std::vector<glm::vec4> targetHeightfield(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
    constexpr std::size_t albedoWordOffset = 2U + heightfieldPaddedElevationWords + heightfieldVertexAttributeWords;
    sourceHeightfield[albedoWordOffset] = glm::vec4{dryPacked, dryPacked, dryPacked, dryPacked};
    targetHeightfield[albedoWordOffset] = glm::vec4{openWaterPacked, openWaterPacked, openWaterPacked, openWaterPacked};
    std::vector<glm::vec4> blendedHeightfield;
    blendHeightfieldRoofWords(sourceHeightfield, targetHeightfield, 0.34f, blendedHeightfield);
    const float blendedWaterAtOneThird =
        unpackSurfaceLiquidWaterFractionFromSafeFloat(blendedHeightfield[albedoWordOffset].x);
    blendHeightfieldRoofWords(sourceHeightfield, targetHeightfield, 0.67f, blendedHeightfield);
    const float blendedWaterAtTwoThirds =
        unpackSurfaceLiquidWaterFractionFromSafeFloat(blendedHeightfield[albedoWordOffset].x);
    const bool transitionBlendValid = std::abs(blendedWaterAtOneThird - (1.0f / 3.0f)) < 1.0e-5f &&
                                      std::abs(blendedWaterAtTwoThirds - (2.0f / 3.0f)) < 1.0e-5f;

    const bool clipmapSeismicAndDrawdownValid = verifySurfaceClipmapSeismicAndCoastalDrawdownParity();
    std::printf("[surface-lighting] water-pack-heightfield safeFloat=%d foamPack=%d "
                "slopedPlan=%d overlayClear=%d transitionBlend=%d clipmapSeismicDrawdown=%d\n",
                safeFloatValid ? 1 : 0, breakingFoamPackingValid ? 1 : 0, slopedWaterSamplingGuardValid ? 1 : 0,
                liveOverlayWaterClearingValid ? 1 : 0, transitionBlendValid ? 1 : 0,
                clipmapSeismicAndDrawdownValid ? 1 : 0);
    return safeFloatValid && breakingFoamPackingValid && slopedWaterSamplingGuardValid &&
           liveOverlayWaterClearingValid && transitionBlendValid && clipmapSeismicAndDrawdownValid;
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
    return verifyWaterPackingAndHeightfieldUnitChecks() && venus92WarmAndVisible && earth1BarBlueAndGlint &&
           nightStaysDark && vacuumDryRockMatte && flashlightWaterPhysical && moonlitOceanReflections &&
           farFieldGpuWavesActive && shallowTransparentSeabedVisible;
}

} // namespace derivean::application::test
