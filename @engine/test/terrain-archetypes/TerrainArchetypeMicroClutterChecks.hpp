#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/TerrainArchetypeMicroClutterSandboxChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateMicroClutterArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test::detail {

[[nodiscard]] inline std::size_t countMicroClutterCategory(
    const std::vector<terrainArchetypes::ArchetypeInstanceRecord>& records, std::uint16_t categoryCode) noexcept {
    return static_cast<std::size_t>(std::count_if(records.begin(), records.end(), [categoryCode](const auto& record) {
        return record.categoryCode == categoryCode;
    }));
}

[[nodiscard]] inline bool verifyTerrainArchetypeMicroClutter(core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;
    using namespace surfaceVolumetricTerrain;

    const ArchetypeLodContext nearLod{0U, 16.0, 24.0, 0.25, 0.04};
    const ArchetypeLodContext pastGrassCutoffLod{1U, 32.0, 85.0, 0.50, 0.14};
    const ArchetypeLodContext beyondCutoffLod{1U, 32.0, 160.0, 0.50, 0.05};
    const ArchetypeLodContext coarseLod{2U, 64.0, 40.0, 1.0, 0.05};

    auto checkSite = [&](const WorldArchetypeContext& context, const ArchetypeVolumeSample& volume,
                         const ArchetypeLodContext& lodContext) {
        return evaluateMicroClutterArchetype(context.worldPositionMeters, context, evaluateRegionalArchetype(context),
                                             volume, lodContext);
    };

    // 1. Angular talus blocks (4U) across mountain scree, canyon talus, pillar bases, glacial moraine, impact slumps.
    WorldArchetypeContext alpineScreeContext{};
    alpineScreeContext.unitDirection = core::normalizeVector({0.48, 0.72, 0.50});
    alpineScreeContext.elevationMeters = 2'150.0;
    alpineScreeContext.surfaceTemperatureKelvin = 273.0;
    alpineScreeContext.crustalTotalThicknessMeters = 46'000.0;
    alpineScreeContext.basaltFraction = 0.14;
    alpineScreeContext.felsicFraction = 0.78;
    alpineScreeContext.carbonateFraction = 0.08;
    alpineScreeContext.brittleDamage = 0.45;
    alpineScreeContext.localSlopeGradient = 0.62;
    alpineScreeContext.planetSeed = 594U;
    alpineScreeContext.worldPositionMeters = makeRadialQueryPosition(alpineScreeContext, 0.0);

    WorldArchetypeContext canyonTalusContext = alpineScreeContext;
    canyonTalusContext.elevationMeters = 880.0;
    canyonTalusContext.crustalTotalThicknessMeters = 33'000.0;
    canyonTalusContext.surfaceTemperatureKelvin = 301.5;
    canyonTalusContext.brittleDamage = 0.03;
    canyonTalusContext.coarseSiliciclasticThicknessMeters = 165.0;
    canyonTalusContext.fineSiliciclasticThicknessMeters = 155.0;
    canyonTalusContext.carbonateThicknessMeters = 95.0;
    canyonTalusContext.sedimentLithificationFraction = 0.90;
    canyonTalusContext.budykoAridityIndex = 9.03;
    canyonTalusContext.vegetationCarbonKilogramsPerSquareMeter = 0.14;
    canyonTalusContext.worldPositionMeters = makeRadialQueryPosition(canyonTalusContext, 0.0);

    WorldArchetypeContext pillarBaseContext = canyonTalusContext;
    pillarBaseContext.elevationMeters = 420.0;
    pillarBaseContext.surfaceTemperatureKelvin = 286.5;
    pillarBaseContext.fineSiliciclasticThicknessMeters = 24.0;
    pillarBaseContext.carbonateThicknessMeters = 8.0;
    pillarBaseContext.brittleDamage = 0.19;
    pillarBaseContext.budykoAridityIndex = 1.51;
    pillarBaseContext.poreMoistureFraction = 0.15;
    pillarBaseContext.vegetationCarbonKilogramsPerSquareMeter = 0.58;
    pillarBaseContext.worldPositionMeters = makeRadialQueryPosition(pillarBaseContext, 0.0);

    WorldArchetypeContext impactSlumpContext = alpineScreeContext;
    impactSlumpContext.elevationMeters = 440.0;
    impactSlumpContext.crustalTotalThicknessMeters = 30'000.0;
    impactSlumpContext.surfaceTemperatureKelvin = 285.0;
    impactSlumpContext.soilThicknessMeters = 1.35;
    impactSlumpContext.brittleDamage = 0.84;
    impactSlumpContext.budykoAridityIndex = 7.5;
    impactSlumpContext.worldPositionMeters = makeRadialQueryPosition(impactSlumpContext, 0.0);

    WorldArchetypeContext glacialContext = alpineScreeContext;
    glacialContext.elevationMeters = 620.0;
    glacialContext.surfaceTemperatureKelvin = 254.0;
    glacialContext.surfaceIceFraction = 0.94;
    glacialContext.glacialErosionDepthMeters = 280.0;
    glacialContext.localSlopeGradient = 0.18;
    glacialContext.worldPositionMeters = makeRadialQueryPosition(glacialContext, 0.0);

    // 2. Rounded river boulders (5U) in cascade pools & woodland streams + grass tufts (6U) & negative controls.
    WorldArchetypeContext cascadePoolContext = pillarBaseContext;
    cascadePoolContext.elevationMeters = 360.0;
    cascadePoolContext.surfaceTemperatureKelvin = 291.5;
    cascadePoolContext.coarseSiliciclasticThicknessMeters = 16.0;
    cascadePoolContext.fineSiliciclasticThicknessMeters = 12.0;
    cascadePoolContext.carbonateThicknessMeters = 150.0;
    cascadePoolContext.carbonateFraction = 0.80;
    cascadePoolContext.poreMoistureFraction = 0.62;
    cascadePoolContext.runoffDischargeCubicMetersPerSecond = 210.0;
    cascadePoolContext.budykoAridityIndex = 0.85;
    cascadePoolContext.localSlopeGradient = 0.06;
    cascadePoolContext.worldPositionMeters = makeRadialQueryPosition(cascadePoolContext, 0.0);

    WorldArchetypeContext forestContext = cascadePoolContext;
    forestContext.elevationMeters = 240.0;
    forestContext.surfaceTemperatureKelvin = 285.0;
    forestContext.carbonateThicknessMeters = 2.0;
    forestContext.carbonateFraction = 0.04;
    forestContext.soilThicknessMeters = 1.25;
    forestContext.poreMoistureFraction = 0.55;
    forestContext.runoffDischargeCubicMetersPerSecond = 102.0;
    forestContext.budykoAridityIndex = 1.05;
    forestContext.vegetationCarbonKilogramsPerSquareMeter = 4.2;
    forestContext.localSlopeGradient = 0.05;
    forestContext.worldPositionMeters = makeRadialQueryPosition(forestContext, 0.0);

    WorldArchetypeContext moltenContext = forestContext;
    moltenContext.surfaceTemperatureKelvin = 1'820.0;
    moltenContext.surfaceLiquidFraction = 0.78;
    moltenContext.vegetationCarbonKilogramsPerSquareMeter = 0.0;
    moltenContext.worldPositionMeters = makeRadialQueryPosition(moltenContext, 0.0);

    WorldArchetypeContext sheerCliffContext = forestContext;
    sheerCliffContext.localSlopeGradient = 1.35;

    const ArchetypeVolumeSample talusVolume{.linearAlbedoRgb = {0.22f, 0.23f, 0.24f},
                                            .roughness = 0.89f,
                                            .temperatureKelvin = 273.0f,
                                            .primaryMatterClass = volumetricMatterTalusScree,
                                            .isFallbackGrey = false};
    ArchetypeVolumeSample moraineVolume = talusVolume;
    moraineVolume.temperatureKelvin = 254.0f;
    const ArchetypeVolumeSample glacialIceVolume{.linearAlbedoRgb = {0.84f, 0.86f, 0.90f},
                                                 .roughness = 0.52f,
                                                 .temperatureKelvin = 254.0f,
                                                 .primaryMatterClass = volumetricMatterSnowFirn,
                                                 .snowIceCoverFraction = 1.0f,
                                                 .isFallbackGrey = false};
    const ArchetypeVolumeSample wetPoolVolume{.linearAlbedoRgb = {0.14f, 0.45f, 0.48f},
                                              .roughness = 0.14f,
                                              .temperatureKelvin = 291.5f,
                                              .wetnessFraction = 0.92f,
                                              .primaryMatterClass = volumetricMatterCarbonateLimestone,
                                              .isFallbackGrey = false};
    const ArchetypeVolumeSample wetBrookVolume{.linearAlbedoRgb = {0.15f, 0.14f, 0.12f},
                                               .roughness = 0.28f,
                                               .temperatureKelvin = 285.0f,
                                               .wetnessFraction = 0.82f,
                                               .primaryMatterClass = volumetricMatterTalusScree,
                                               .isFallbackGrey = false};
    const ArchetypeVolumeSample meadowVolume{.linearAlbedoRgb = {0.08f, 0.15f, 0.05f},
                                             .roughness = 0.91f,
                                             .temperatureKelvin = 285.0f,
                                             .primaryMatterClass = volumetricMatterOrganicTurfMoss,
                                             .isFallbackGrey = false};
    ArchetypeVolumeSample aridScrubVolume = meadowVolume;
    aridScrubVolume.temperatureKelvin = 301.5f;
    const ArchetypeVolumeSample moltenVolume{.linearAlbedoRgb = chilledSilicateCrustAlbedoRgb,
                                             .roughness = 0.76f,
                                             .temperatureKelvin = 1'050.0f,
                                             .moltenCrustWeight = 0.85f,
                                             .isFallbackGrey = false};

    const auto alpineTalus = checkSite(alpineScreeContext, talusVolume, nearLod);
    const auto canyonTalus = checkSite(canyonTalusContext, talusVolume, nearLod);
    const auto pillarTalus = checkSite(pillarBaseContext, talusVolume, nearLod);
    const auto impactTalus = checkSite(impactSlumpContext, talusVolume, nearLod);
    const auto glacialMoraine = checkSite(glacialContext, moraineVolume, nearLod);
    const auto glacialIce = checkSite(glacialContext, glacialIceVolume, nearLod);
    const auto cascadeBoulders = checkSite(cascadePoolContext, wetPoolVolume, nearLod);
    const auto brookBoulders = checkSite(forestContext, wetBrookVolume, nearLod);
    const auto forestGrassNear = checkSite(forestContext, meadowVolume, nearLod);
    const auto forestGrassPast80m = checkSite(forestContext, meadowVolume, pastGrassCutoffLod);
    const auto forestBeyondCutoff = checkSite(forestContext, meadowVolume, beyondCutoffLod);
    const auto forestCoarseLod = checkSite(forestContext, meadowVolume, coarseLod);
    const auto desertRim = checkSite(canyonTalusContext, aridScrubVolume, nearLod);
    const auto moltenClasts = checkSite(moltenContext, moltenVolume, nearLod);
    const auto sheerCliff = checkSite(sheerCliffContext, meadowVolume, nearLod);

    const bool gatesValid =
        countMicroClutterCategory(alpineTalus, microClutterCategoryAngularTalusBlock) > 0U &&
        countMicroClutterCategory(canyonTalus, microClutterCategoryAngularTalusBlock) > 0U &&
        countMicroClutterCategory(pillarTalus, microClutterCategoryAngularTalusBlock) > 0U &&
        countMicroClutterCategory(impactTalus, microClutterCategoryAngularTalusBlock) > 0U &&
        countMicroClutterCategory(glacialMoraine, microClutterCategoryAngularTalusBlock) > 0U && glacialIce.empty() &&
        countMicroClutterCategory(cascadeBoulders, microClutterCategoryRoundedRiverBoulder) > 0U &&
        countMicroClutterCategory(brookBoulders, microClutterCategoryRoundedRiverBoulder) > 0U &&
        countMicroClutterCategory(forestGrassNear, microClutterCategoryGroundVegetationTuft) > 0U &&
        countMicroClutterCategory(forestGrassPast80m, microClutterCategoryGroundVegetationTuft) == 0U &&
        countMicroClutterCategory(desertRim, microClutterCategoryGroundVegetationTuft) == 0U &&
        countMicroClutterCategory(moltenClasts, microClutterCategoryGroundVegetationTuft) == 0U &&
        countMicroClutterCategory(moltenClasts, microClutterCategoryChilledCrustBlock) > 0U &&
        countMicroClutterCategory(sheerCliff, microClutterCategoryGroundVegetationTuft) == 0U &&
        forestBeyondCutoff.empty() && forestBeyondCutoff.capacity() == 0U && forestCoarseLod.empty() &&
        forestCoarseLod.capacity() == 0U && validateMicroClutterRecords(alpineTalus) &&
        validateMicroClutterRecords(cascadeBoulders) && validateMicroClutterRecords(brookBoulders) &&
        validateMicroClutterRecords(forestGrassNear) && validateMicroClutterRecords(moltenClasts);
    if (!gatesValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeMicroClutterChecks: physical gating check failed\n");
        return false;
    }

    // 3. Zero-seam tile partitioning: 32x32 m tile == exact bit-for-bit union of its four 16x16 m child tiles.
    auto parentTile = evaluateMicroClutterTileInstances(
        makeMicroClutterTestTileBounds(forestContext.unitDirection, 0.0, 0.0, 32.0), forestContext, nearLod);
    std::vector<ArchetypeInstanceRecord> childUnion;
    for (int southQuad = 0; southQuad < 2; ++southQuad) {
        for (int eastQuad = 0; eastQuad < 2; ++eastQuad) {
            const auto child = evaluateMicroClutterTileInstances(
                makeMicroClutterTestTileBounds(forestContext.unitDirection, eastQuad * 16.0, southQuad * 16.0, 16.0),
                forestContext, nearLod);
            childUnion.insert(childUnion.end(), child.begin(), child.end());
        }
    }
    auto sortBySeed = [](auto& list) {
        std::sort(list.begin(), list.end(), [](const auto& left, const auto& right) {
            return left.deterministicSeed < right.deterministicSeed;
        });
    };
    sortBySeed(parentTile);
    sortBySeed(childUnion);
    const auto farTile = evaluateMicroClutterTileInstances(
        makeMicroClutterTestTileBounds(forestContext.unitDirection, 0.0, 0.0, 32.0), forestContext, beyondCutoffLod);
    if (parentTile.empty() || parentTile != childUnion || !farTile.empty() || farTile.capacity() != 0U ||
        !validateMicroClutterRecords(parentTile)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeMicroClutterChecks: zero-seam tile partition failed\n");
        return false;
    }
    return verifySandboxMicroClutterDeterminismAndCoverage(fourThreadQueue);
}

} // namespace derivean::engine::test::detail
