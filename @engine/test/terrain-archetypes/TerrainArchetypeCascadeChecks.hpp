#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeDetail.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeMatter.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyCarbonateCascadeTerraceArchetype(
    const simulation::planetColumns::PlanetColumns& baseColumns, core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    // 1. Regional classification: wet carbonate karst vs arid canyon, quartz pillars, alpine fold belt, and glacial.
    WorldArchetypeContext cascadeContext{};
    cascadeContext.unitDirection = core::normalizeVector(core::Vector3Double{0.60, 0.48, 0.64});
    cascadeContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    cascadeContext.elevationMeters = 360.0;
    cascadeContext.solidSeabedElevationMeters = 360.0;
    cascadeContext.worldPositionMeters = makeRadialQueryPosition(cascadeContext, 0.0);
    cascadeContext.crustalTotalThicknessMeters = 34'000.0;
    cascadeContext.brittleDamage = 0.08;
    cascadeContext.localSlopeGradient = 0.045;
    cascadeContext.surfaceTemperatureKelvin = 291.0;
    cascadeContext.coarseSiliciclasticThicknessMeters = 18.0;
    cascadeContext.fineSiliciclasticThicknessMeters = 12.0;
    cascadeContext.carbonateThicknessMeters = 145.0;
    cascadeContext.sedimentLithificationFraction = 0.86;
    cascadeContext.felsicFraction = 0.14;
    cascadeContext.basaltFraction = 0.06;
    cascadeContext.carbonateFraction = 0.80;
    cascadeContext.poreMoistureFraction = 0.58;
    cascadeContext.runoffDischargeCubicMetersPerSecond = 68.0;
    cascadeContext.budykoAridityIndex = 0.68;
    cascadeContext.vegetationCarbonKilogramsPerSquareMeter = 0.72;
    cascadeContext.planetSeed = 202604U;
    cascadeContext.columnIndex = 77U;

    const RegionalArchetypeWeights cascadeWeights = evaluateRegionalArchetype(cascadeContext);
    WorldArchetypeContext aridCanyonContext = cascadeContext;
    aridCanyonContext.elevationMeters = 950.0;
    aridCanyonContext.coarseSiliciclasticThicknessMeters = 165.0;
    aridCanyonContext.fineSiliciclasticThicknessMeters = 135.0;
    aridCanyonContext.carbonateThicknessMeters = 85.0;
    aridCanyonContext.carbonateFraction = 0.08;
    aridCanyonContext.poreMoistureFraction = 0.0;
    aridCanyonContext.budykoAridityIndex = 2.4;
    WorldArchetypeContext pillarContext = cascadeContext;
    pillarContext.coarseSiliciclasticThicknessMeters = 165.0;
    pillarContext.fineSiliciclasticThicknessMeters = 28.0;
    pillarContext.carbonateThicknessMeters = 8.0;
    pillarContext.carbonateFraction = 0.05;
    pillarContext.poreMoistureFraction = 0.0;
    pillarContext.brittleDamage = 0.18;
    WorldArchetypeContext alpineContext = cascadeContext;
    alpineContext.elevationMeters = 2'150.0;
    alpineContext.crustalTotalThicknessMeters = 46'000.0;
    alpineContext.brittleDamage = 0.42;
    WorldArchetypeContext glacialContext = cascadeContext;
    glacialContext.surfaceTemperatureKelvin = 258.0;
    glacialContext.surfaceIceFraction = 0.85;
    glacialContext.glacialErosionDepthMeters = 180.0;
    if (cascadeWeights.primaryIdentifier != ArchetypeIdentifier::CarbonateCascadeTerrace || cascadeWeights.isFallback ||
        evaluateRegionalArchetype(aridCanyonContext).primaryIdentifier !=
            ArchetypeIdentifier::StratifiedFluvialIncision ||
        evaluateRegionalArchetype(pillarContext).primaryIdentifier != ArchetypeIdentifier::JointedArenitePillarField ||
        evaluateRegionalArchetype(alpineContext).primaryIdentifier != ArchetypeIdentifier::OrogenicFoldBelt ||
        evaluateRegionalArchetype(glacialContext).primaryIdentifier != ArchetypeIdentifier::GlacialCryosphereTrough) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: CarbonateCascadeTerrace classification failed\n");
        return false;
    }

    // 2. Stepped pool-and-lip geometry >= 80 m relief anchored >= +8 m above base, zero bedrock/snow overwrite, replay.
    WorldArchetypeContext snowyCheckContext = cascadeContext;
    snowyCheckContext.surfaceTemperatureKelvin = 271.5;
    snowyCheckContext.snowMassKilogramsPerSquareMeter = 320.0;
    core::Vector3Double eastTangent{}, northTangent{};
    core::computeLocalEastNorthTangents(cascadeContext.unitDirection, eastTangent, northTangent);
    double minimumReliefMeters = std::numeric_limits<double>::infinity();
    double maximumReliefMeters = -std::numeric_limits<double>::infinity();
    core::Vector3Double foundCurtainDirection = cascadeContext.unitDirection;
    core::Vector3Double foundPoolDirection = cascadeContext.unitDirection;
    double highestCurtainMask = 0.0, highestPoolMask = 0.0;
    const auto basis =
        terrainArchetypes::detail::buildGlobalSeededRotationBasis(cascadeContext.planetSeed ^ 0x4341534341444531ULL);
    const auto frames =
        terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(cascadeContext.planetSeed ^ 0x4341534341444532ULL);

    for (int offsetNorth = -1'400; offsetNorth <= 1'400; offsetNorth += 56) {
        for (int offsetEast = -1'400; offsetEast <= 1'400; offsetEast += 56) {
            const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
                cascadeContext.unitDirection,
                core::addVectors(
                    core::scaleVector(eastTangent, static_cast<double>(offsetEast) / cascadeContext.planetRadiusMeters),
                    core::scaleVector(northTangent,
                                      static_cast<double>(offsetNorth) / cascadeContext.planetRadiusMeters))));
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, cascadeContext.planetRadiusMeters + cascadeContext.elevationMeters);
            const ArchetypeLodContext fineBudget{.horizontalFilterWidthMeters = 1.0};
            const LocalFeatureArchetypeResult firstSample =
                evaluateLocalFeatureArchetype(queryPoint, snowyCheckContext, cascadeWeights, fineBudget);
            if (firstSample !=
                    evaluateLocalFeatureArchetype(queryPoint, snowyCheckContext, cascadeWeights, fineBudget) ||
                firstSample.volume.bareBedrockExposure != 0.0f || firstSample.volume.snowCapThicknessMeters != 0.0f ||
                firstSample.volume.threeDimensionalDetailAmplitudeMeters > 2.4f) {
                std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: CarbonateCascadeTerrace invariants failed\n");
                return false;
            }
            const double reliefDeltaMeters = -firstSample.volume.signedDistanceMeters;
            minimumReliefMeters = std::min(minimumReliefMeters, reliefDeltaMeters);
            maximumReliefMeters = std::max(maximumReliefMeters, reliefDeltaMeters);
            const auto pointSample = terrainArchetypes::detail::evaluateCarbonateCascadePoint(
                shiftedDirection, cascadeContext, 0.5, basis, frames);
            if (pointSample.damCurtainWallMask > highestCurtainMask && pointSample.corridorInteriorMask > 0.85) {
                highestCurtainMask = pointSample.damCurtainWallMask;
                foundCurtainDirection = shiftedDirection;
            }
            if (pointSample.poolWaterMask > highestPoolMask && pointSample.corridorInteriorMask > 0.85) {
                highestPoolMask = pointSample.poolWaterMask;
                foundPoolDirection = shiftedDirection;
            }
        }
    }
    if (!(minimumReliefMeters >= 8.0 && (maximumReliefMeters - minimumReliefMeters) >= 80.0 &&
          highestCurtainMask > 0.65 && highestPoolMask > 0.85)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: CarbonateCascadeTerrace relief invalid [%.1f, %.1f] m\n",
                     minimumReliefMeters, maximumReliefMeters);
        return false;
    }

    // 3. Band A 3D fluted curtain Nyquist/derivative gates: |delta| <= 1.7 m, |d/dy| <= 0.38, zero on pools & Band B.
    const auto curtainSample = terrainArchetypes::detail::evaluateCarbonateCascadePoint(
        foundCurtainDirection, cascadeContext, 0.5, basis, frames);
    const double curtainMacroElevation = cascadeContext.elevationMeters + curtainSample.reliefMeters;
    double maximumDetailMagnitude = 0.0, maximumVerticalDerivative = 0.0;
    for (int offsetStep = -12; offsetStep <= 12; ++offsetStep) {
        const double queryElevation = curtainMacroElevation + 0.5 * static_cast<double>(offsetStep);
        const double deltaCenter = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
            core::scaleVector(foundCurtainDirection, cascadeContext.planetRadiusMeters + queryElevation),
            queryElevation, curtainMacroElevation, cascadeContext, cascadeWeights, 0.5);
        const double deltaAbove = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
            core::scaleVector(foundCurtainDirection, cascadeContext.planetRadiusMeters + queryElevation + 0.25),
            queryElevation + 0.25, curtainMacroElevation, cascadeContext, cascadeWeights, 0.5);
        maximumDetailMagnitude = std::max(maximumDetailMagnitude, std::abs(deltaCenter));
        maximumVerticalDerivative = std::max(maximumVerticalDerivative, std::abs(deltaAbove - deltaCenter) / 0.25);
    }
    const double poolElevation =
        cascadeContext.elevationMeters +
        terrainArchetypes::detail::evaluateCarbonateCascadePoint(foundPoolDirection, cascadeContext, 0.5, basis, frames)
            .reliefMeters;
    const double poolDetailDelta = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
        core::scaleVector(foundPoolDirection, cascadeContext.planetRadiusMeters + poolElevation), poolElevation,
        poolElevation, cascadeContext, cascadeWeights, 0.5);
    const double coarseDetailDelta = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
        core::scaleVector(foundCurtainDirection, cascadeContext.planetRadiusMeters + curtainMacroElevation),
        curtainMacroElevation, curtainMacroElevation, cascadeContext, cascadeWeights, 8.0);
    if (!(maximumDetailMagnitude > 0.12 && maximumDetailMagnitude <= 1.7 && maximumVerticalDerivative <= 0.38 &&
          std::abs(poolDetailDelta) < 1.0e-6 && std::abs(coarseDetailDelta) < 1.0e-6)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: CarbonateCascadeTerrace 3D curtain gate failed\n");
        return false;
    }

    // 4. Optics: mirror-gloss turquoise pool, chalky ivory travertine lip, mossy vegetated vs bare barren karst wall.
    const auto poolMatter = terrainArchetypes::detail::evaluateCarbonateCascadeSurfaceMatter(
        makeRadialQueryPosition(cascadeContext, 45.0), cascadeContext.elevationMeters + 45.0, 0.99,
        {.corridorInteriorMask = 1.0, .poolWaterMask = 1.0, .poolShallowRimFactor = 0.20}, cascadeContext);
    const auto rimMatter = terrainArchetypes::detail::evaluateCarbonateCascadeSurfaceMatter(
        makeRadialQueryPosition(cascadeContext, 46.5), cascadeContext.elevationMeters + 46.5, 0.92,
        {.corridorInteriorMask = 1.0, .travertineRimMask = 1.0}, cascadeContext);
    const terrainArchetypes::detail::CarbonateCascadePointSample valleyWall{.corridorInteriorMask = 0.0,
                                                                            .lateralNormalizedDistance = 1.4};
    const auto vegetatedWallMatter = terrainArchetypes::detail::evaluateCarbonateCascadeSurfaceMatter(
        makeRadialQueryPosition(cascadeContext, 120.0), cascadeContext.elevationMeters + 120.0, 0.88, valleyWall,
        cascadeContext);
    WorldArchetypeContext barrenContext = cascadeContext;
    barrenContext.vegetationCarbonKilogramsPerSquareMeter = 0.0;
    const auto barrenWallMatter = terrainArchetypes::detail::evaluateCarbonateCascadeSurfaceMatter(
        makeRadialQueryPosition(barrenContext, 120.0), barrenContext.elevationMeters + 120.0, 0.88, valleyWall,
        barrenContext);
    if (!(poolMatter.linearAlbedoRgb.b > poolMatter.linearAlbedoRgb.r * 2.2f &&
          poolMatter.linearAlbedoRgb.g > poolMatter.linearAlbedoRgb.r * 2.0f && poolMatter.roughness <= 0.08f &&
          poolMatter.wetnessFraction >= 0.95f && rimMatter.linearAlbedoRgb.r > 0.60f &&
          rimMatter.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterCarbonateLimestone &&
          vegetatedWallMatter.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss &&
          vegetatedWallMatter.linearAlbedoRgb.g > vegetatedWallMatter.linearAlbedoRgb.r &&
          barrenWallMatter.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterCarbonateLimestone &&
          barrenWallMatter.linearAlbedoRgb.r >= barrenWallMatter.linearAlbedoRgb.g - 0.03f &&
          rimMatter.bareBedrockExposure == 0.0f)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: CarbonateCascadeTerrace optics check failed\n");
        return false;
    }

    // 5. Planet catalog pin selection lands CarbonateCascadeTerrace pins on wettest thick carbonate karst (1T == NT).
    auto cascadeColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    cascadeColumns->revision = baseColumns.revision + 65U;
    std::uint32_t expectedBestColumn = 0U;
    double highestCarbonateThicknessMeters = -1.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < cascadeColumns->columnCount(); ++columnIndex) {
        const double areaSquareMeters = std::max(cascadeColumns->grid->cellAreasSquareMeters[columnIndex], 1.0);
        const auto& direction = cascadeColumns->grid->cellDirections[columnIndex];
        const bool isKarstBelt = direction.coordinateY > -0.35 && direction.coordinateY < 0.35;
        cascadeColumns->surfaceTemperatureKelvin[columnIndex] = 290.0;
        cascadeColumns->surfaceLiquidFraction[columnIndex] = 0.0;
        cascadeColumns->waterMassKilograms[columnIndex] = 0.0;
        cascadeColumns->crustalTotalThicknessMeters[columnIndex] = 34'000.0;
        cascadeColumns->elevationMeters[columnIndex] = isKarstBelt ? 360.0 : 12.0;
        const double carbonateMeters =
            isKarstBelt
                ? (80.0 + 95.0 * (0.35 - std::abs(direction.coordinateY)) + 70.0 * std::max(0.0, direction.coordinateX))
                : 0.0;
        cascadeColumns->crustCarbonateCarbonDioxideMassKilograms[columnIndex] =
            (areaSquareMeters * simulation::planetColumns::carbonateRockDensityKilogramsPerCubicMeter *
             carbonateMeters) /
            simulation::planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
        cascadeColumns->crustalPoreFluidMassKilograms[columnIndex] = isKarstBelt ? (areaSquareMeters * 420.0) : 0.0;
        cascadeColumns->sedimentLithificationFraction[columnIndex] = isKarstBelt ? 0.85 : 0.0;
        if (isKarstBelt && carbonateMeters > highestCarbonateThicknessMeters) {
            highestCarbonateThicknessMeters = carbonateMeters;
            expectedBestColumn = columnIndex;
        }
    }
    const PlanetArchetypeCatalog catalogSingle =
        buildPlanetArchetypeCatalog(*cascadeColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, nullptr);
    const PlanetArchetypeCatalog catalogFour =
        buildPlanetArchetypeCatalog(*cascadeColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, &fourThreadQueue);
    const auto& cascadeSummary =
        catalogSingle.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::CarbonateCascadeTerrace)];
    const bool sawTopCascadePin =
        std::any_of(catalogSingle.pins.begin(), catalogSingle.pins.end(), [&](const auto& pin) {
            return pin.identifier == ArchetypeIdentifier::CarbonateCascadeTerrace &&
                   pin.columnIndex == expectedBestColumn;
        });
    if (!(catalogSingle == catalogFour && cascadeSummary.columnCount > 0U && cascadeSummary.pinCount >= 1U &&
          sawTopCascadePin)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: CarbonateCascadeTerrace catalog pin selection failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
