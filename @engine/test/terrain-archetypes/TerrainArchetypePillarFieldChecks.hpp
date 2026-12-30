#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalBolideAndAreniteProjections.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteDetail.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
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

[[nodiscard]] inline bool verifyJointedArenitePillarFieldArchetype(
    const simulation::planetColumns::PlanetColumns& baseColumns, core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    // 1. Regional classification: quartz-sandstone jointed tableland vs shale/carbonate canyon, alpine & glacial.
    WorldArchetypeContext pillarContext{};
    pillarContext.unitDirection = core::normalizeVector(core::Vector3Double{0.60, 0.48, 0.64});
    pillarContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    pillarContext.elevationMeters = 420.0;
    pillarContext.solidSeabedElevationMeters = 420.0;
    pillarContext.worldPositionMeters = makeRadialQueryPosition(pillarContext, 0.0);
    pillarContext.crustalTotalThicknessMeters = 34'000.0;
    pillarContext.brittleDamage = 0.18;
    pillarContext.localSlopeGradient = 0.04;
    pillarContext.surfaceTemperatureKelvin = 286.0;
    pillarContext.coarseSiliciclasticThicknessMeters = 165.0;
    pillarContext.fineSiliciclasticThicknessMeters = 28.0;
    pillarContext.carbonateThicknessMeters = 10.0;
    pillarContext.sedimentLithificationFraction = 0.88;
    pillarContext.felsicFraction = 0.70;
    pillarContext.basaltFraction = 0.24;
    pillarContext.carbonateFraction = 0.06;
    pillarContext.vegetationCarbonKilogramsPerSquareMeter = 0.55;
    pillarContext.planetSeed = 202604U;
    pillarContext.columnIndex = 64U;

    const RegionalArchetypeWeights pillarWeights = evaluateRegionalArchetype(pillarContext);
    WorldArchetypeContext mixedCanyonContext = pillarContext;
    mixedCanyonContext.elevationMeters = 950.0;
    mixedCanyonContext.coarseSiliciclasticThicknessMeters = 120.0;
    mixedCanyonContext.fineSiliciclasticThicknessMeters = 135.0;
    mixedCanyonContext.carbonateThicknessMeters = 95.0;
    mixedCanyonContext.brittleDamage = 0.04;
    WorldArchetypeContext alpineContext = pillarContext;
    alpineContext.elevationMeters = 2'100.0;
    alpineContext.crustalTotalThicknessMeters = 46'000.0;
    alpineContext.brittleDamage = 0.42;
    WorldArchetypeContext coldGlacialContext = pillarContext;
    coldGlacialContext.surfaceTemperatureKelvin = 258.0;
    coldGlacialContext.surfaceIceFraction = 0.85;
    coldGlacialContext.glacialErosionDepthMeters = 180.0;
    if (pillarWeights.primaryIdentifier != ArchetypeIdentifier::JointedArenitePillarField || pillarWeights.isFallback ||
        evaluateRegionalArchetype(mixedCanyonContext).primaryIdentifier !=
            ArchetypeIdentifier::StratifiedFluvialIncision ||
        evaluateRegionalArchetype(alpineContext).primaryIdentifier != ArchetypeIdentifier::OrogenicFoldBelt ||
        evaluateRegionalArchetype(coldGlacialContext).primaryIdentifier !=
            ArchetypeIdentifier::GlacialCryosphereTrough) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: JointedArenitePillarField classification failed\n");
        return false;
    }

    // 2. Chasm-to-pillar vertical relief >= 45 m anchored >= +6 m above baseElevation, bareBedrockExposure == 0,
    //    bypassed flat snow overwrite, amplitude <= 3 m, and bitwise determinism on repeat evaluation.
    WorldArchetypeContext snowyCheckContext = pillarContext;
    snowyCheckContext.surfaceTemperatureKelvin = 271.5;
    snowyCheckContext.snowMassKilogramsPerSquareMeter = 320.0;
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(pillarContext.unitDirection, eastTangent, northTangent);
    double minimumReliefMeters = std::numeric_limits<double>::infinity();
    double maximumReliefMeters = -std::numeric_limits<double>::infinity();
    for (int offsetNorth = -1'200; offsetNorth <= 1'200; offsetNorth += 40) {
        for (int offsetEast = -1'200; offsetEast <= 1'200; offsetEast += 40) {
            const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
                pillarContext.unitDirection,
                core::addVectors(
                    core::scaleVector(eastTangent, static_cast<double>(offsetEast) / pillarContext.planetRadiusMeters),
                    core::scaleVector(northTangent,
                                      static_cast<double>(offsetNorth) / pillarContext.planetRadiusMeters))));
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, pillarContext.planetRadiusMeters + pillarContext.elevationMeters);
            const ArchetypeLodContext fineLodContext{
                .lodLevel = 2U, .tileEdgeMeters = 64.0, .horizontalFilterWidthMeters = 1.0};
            const LocalFeatureArchetypeResult firstSample =
                evaluateLocalFeatureArchetype(queryPoint, snowyCheckContext, pillarWeights, fineLodContext);
            const LocalFeatureArchetypeResult secondSample =
                evaluateLocalFeatureArchetype(queryPoint, snowyCheckContext, pillarWeights, fineLodContext);
            if (firstSample != secondSample || firstSample.volume.bareBedrockExposure != 0.0f ||
                firstSample.volume.snowCapThicknessMeters != 0.0f ||
                firstSample.volume.threeDimensionalDetailAmplitudeMeters > 3.0f) {
                std::fprintf(stderr,
                             "[FAIL] TerrainArchetypeTests: JointedArenitePillarField determinism/invariants failed\n");
                return false;
            }
            const double reliefDeltaMeters = -firstSample.volume.signedDistanceMeters;
            minimumReliefMeters = std::min(minimumReliefMeters, reliefDeltaMeters);
            maximumReliefMeters = std::max(maximumReliefMeters, reliefDeltaMeters);
        }
    }
    if (!(minimumReliefMeters >= 6.0 && (maximumReliefMeters - minimumReliefMeters) >= 45.0)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: JointedArenitePillarField relief span invalid [%.1f, %.1f] m\n",
                     minimumReliefMeters, maximumReliefMeters);
        return false;
    }

    // 3. Band A 3D overhanging ironstone cornice gate: bounded (<= 2.2 m, |d/dy| <= 0.42), zero on floor & Band B.
    double maximumOverhangMagnitudeMeters = 0.0;
    double maximumVerticalDerivative = 0.0;
    for (int heightStep = 14; heightStep <= 74; ++heightStep) {
        const double shaftElevationMeters = pillarContext.elevationMeters + 10.0 + static_cast<double>(heightStep);
        const core::Vector3Double shaftPosition =
            core::scaleVector(pillarContext.unitDirection, pillarContext.planetRadiusMeters + shaftElevationMeters);
        const double deltaCenter = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
            shaftPosition, shaftElevationMeters, shaftElevationMeters, pillarContext, pillarWeights, 0.5);
        const double deltaAbove = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
            core::scaleVector(pillarContext.unitDirection,
                              pillarContext.planetRadiusMeters + shaftElevationMeters + 0.25),
            shaftElevationMeters + 0.25, shaftElevationMeters, pillarContext, pillarWeights, 0.5);
        maximumOverhangMagnitudeMeters = std::max(maximumOverhangMagnitudeMeters, std::abs(deltaCenter));
        maximumVerticalDerivative = std::max(maximumVerticalDerivative, std::abs(deltaAbove - deltaCenter) / 0.25);
    }
    const double floorDelta = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
        makeRadialQueryPosition(pillarContext, 9.0), pillarContext.elevationMeters + 9.0,
        pillarContext.elevationMeters + 9.0, pillarContext, pillarWeights, 0.5);
    const double coarseDelta = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
        makeRadialQueryPosition(pillarContext, 44.0), pillarContext.elevationMeters + 44.0,
        pillarContext.elevationMeters + 44.0, pillarContext, pillarWeights, 12.0);
    if (!(maximumOverhangMagnitudeMeters > 0.55 && maximumOverhangMagnitudeMeters <= 2.2 &&
          maximumVerticalDerivative <= 0.42 && std::abs(floorDelta) < 1.0e-6 && std::abs(coarseDelta) < 1.0e-6)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: JointedArenitePillarField 3D cornice gate failed "
                     "(max=%.2f dDy=%.3f floor=%.3f coarse=%.3f)\n",
                     maximumOverhangMagnitudeMeters, maximumVerticalDerivative, floorDelta, coarseDelta);
        return false;
    }

    // 4. Sandstone shaft, rusty ironstone ledge, mossy chasm floor, and barren-world desert quartz sand fallback.
    const terrainArchetypes::detail::JointedArenitePointSample shaftPoint{
        .chasmFloorElevationOffsetMeters = 10.0, .heightAboveChasmFloorMeters = 36.0, .pillarWallMask = 1.0};
    double bestIronstoneHeight = 36.0, bestSandstoneHeight = 36.0, maxStrataWave = -10.0, bestNeutralAbsWave = 10.0;
    for (int heightMeters = 18; heightMeters <= 56; ++heightMeters) {
        const double wave = terrainArchetypes::detail::evaluateJointedAreniteIronstoneStrataWave(
            static_cast<double>(heightMeters), makeRadialQueryPosition(pillarContext, 10.0 + heightMeters),
            pillarContext.planetSeed);
        if (wave > maxStrataWave) {
            maxStrataWave = wave;
            bestIronstoneHeight = static_cast<double>(heightMeters);
        }
        if (std::abs(wave) < bestNeutralAbsWave) {
            bestNeutralAbsWave = std::abs(wave);
            bestSandstoneHeight = static_cast<double>(heightMeters);
        }
    }
    const auto sandstoneMatter = terrainArchetypes::detail::projectJointedAreniteSurfaceMatter(
        makeRadialQueryPosition(pillarContext, 10.0 + bestSandstoneHeight),
        pillarContext.elevationMeters + 10.0 + bestSandstoneHeight, 0.28, shaftPoint, pillarContext);
    const auto ironstoneMatter = terrainArchetypes::detail::projectJointedAreniteSurfaceMatter(
        makeRadialQueryPosition(pillarContext, 10.0 + bestIronstoneHeight),
        pillarContext.elevationMeters + 10.0 + bestIronstoneHeight, 0.28, shaftPoint, pillarContext);
    const terrainArchetypes::detail::JointedArenitePointSample floorPoint{.chasmFloorElevationOffsetMeters = 10.0,
                                                                          .heightAboveChasmFloorMeters = 0.0};
    const auto mossyFloorMatter = terrainArchetypes::detail::projectJointedAreniteSurfaceMatter(
        makeRadialQueryPosition(pillarContext, 10.0), pillarContext.elevationMeters + 10.0, 0.98, floorPoint,
        pillarContext);
    WorldArchetypeContext barrenContext = pillarContext;
    barrenContext.vegetationCarbonKilogramsPerSquareMeter = 0.0;
    const auto barrenFloorMatter = terrainArchetypes::detail::projectJointedAreniteSurfaceMatter(
        makeRadialQueryPosition(barrenContext, 10.0), barrenContext.elevationMeters + 10.0, 0.98, floorPoint,
        barrenContext);
    if (!(sandstoneMatter.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterSandstoneSedimentary &&
          sandstoneMatter.linearAlbedoRgb.r > sandstoneMatter.linearAlbedoRgb.b + 0.045f &&
          ironstoneMatter.linearAlbedoRgb.g < sandstoneMatter.linearAlbedoRgb.g - 0.03f &&
          ironstoneMatter.linearAlbedoRgb.r * sandstoneMatter.linearAlbedoRgb.b >
              sandstoneMatter.linearAlbedoRgb.r * ironstoneMatter.linearAlbedoRgb.b * 1.15f &&
          mossyFloorMatter.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss &&
          mossyFloorMatter.linearAlbedoRgb.g > mossyFloorMatter.linearAlbedoRgb.r &&
          barrenFloorMatter.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterSandAeolian &&
          barrenFloorMatter.linearAlbedoRgb.r > barrenFloorMatter.linearAlbedoRgb.g &&
          sandstoneMatter.bareBedrockExposure == 0.0f)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: JointedArenitePillarField optics check failed\n");
        return false;
    }

    // 5. Planet catalog pin selection lands JointedArenitePillarField pins on thickest jointed sandstone (1T == NT).
    auto pillarColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    pillarColumns->revision = baseColumns.revision + 55U;
    std::uint32_t expectedBestColumn = 0U;
    double highestCoarseThicknessMeters = -1.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < pillarColumns->columnCount(); ++columnIndex) {
        const double areaSquareMeters = std::max(pillarColumns->grid->cellAreasSquareMeters[columnIndex], 1.0);
        const auto& direction = pillarColumns->grid->cellDirections[columnIndex];
        const bool isSandstoneBelt = direction.coordinateY > -0.35 && direction.coordinateY < 0.35;
        pillarColumns->surfaceTemperatureKelvin[columnIndex] = 286.0;
        pillarColumns->surfaceLiquidFraction[columnIndex] = 0.0;
        pillarColumns->waterMassKilograms[columnIndex] = 0.0;
        pillarColumns->crustalTotalThicknessMeters[columnIndex] = 34'000.0;
        pillarColumns->elevationMeters[columnIndex] = isSandstoneBelt ? 440.0 : 25.0;
        pillarColumns->brittleDamage[columnIndex] = isSandstoneBelt ? 0.18 : 0.01;
        const double coarseMeters = isSandstoneBelt ? (95.0 + 110.0 * (0.35 - std::abs(direction.coordinateY)) +
                                                       75.0 * std::max(0.0, direction.coordinateX))
                                                    : 0.0;
        pillarColumns->coarseSiliciclasticMassKilograms[columnIndex] =
            areaSquareMeters * simulation::planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter *
            coarseMeters;
        pillarColumns->fineSiliciclasticMassKilograms[columnIndex] =
            areaSquareMeters * simulation::planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter *
            (isSandstoneBelt ? 20.0 : 0.0);
        pillarColumns->sedimentLithificationFraction[columnIndex] = isSandstoneBelt ? 0.90 : 0.0;
        if (isSandstoneBelt && coarseMeters > highestCoarseThicknessMeters) {
            highestCoarseThicknessMeters = coarseMeters;
            expectedBestColumn = columnIndex;
        }
    }
    const PlanetArchetypeCatalog catalogSingle =
        buildPlanetArchetypeCatalog(*pillarColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, nullptr);
    const PlanetArchetypeCatalog catalogFour =
        buildPlanetArchetypeCatalog(*pillarColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, &fourThreadQueue);
    const auto& pillarSummary =
        catalogSingle.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::JointedArenitePillarField)];
    bool sawTopPillarPin = false;
    for (const PlanetArchetypePin& pin : catalogSingle.pins) {
        if (pin.identifier == ArchetypeIdentifier::JointedArenitePillarField && pin.columnIndex == expectedBestColumn) {
            sawTopPillarPin = true;
        }
    }
    if (!(catalogSingle == catalogFour && pillarSummary.columnCount > 0U && pillarSummary.pinCount >= 1U &&
          sawTopPillarPin)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: JointedArenitePillarField catalog pin selection failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
