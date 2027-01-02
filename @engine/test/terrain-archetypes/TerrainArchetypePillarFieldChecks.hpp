#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalBolideAndAreniteProjections.hpp"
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

    // 2. Chasm-to-pillar vertical relief >= 45 m anchored >= +6 m above baseElevation, bypassed flat snow overwrite,
    //    and bitwise determinism on repeat evaluation.
    WorldArchetypeContext snowyCheckContext = pillarContext;
    snowyCheckContext.surfaceTemperatureKelvin = 271.5;
    snowyCheckContext.snowMassKilogramsPerSquareMeter = 320.0;
    ArchetypeVolumeSample snowyVolumeCheck{.isFallbackGrey = false};
    applyLiveSurficialArchetypeModifiers(snowyCheckContext, pillarWeights, ArchetypeFluidSample{.isFallback = false},
                                         snowyVolumeCheck);
    if (snowyVolumeCheck.bareBedrockExposure != 0.0f || snowyVolumeCheck.snowCapThicknessMeters != 0.0f) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: JointedArenitePillarField snow-bypass invariant failed\n");
        return false;
    }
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
            const ArchetypeLandCornerElevationSample firstSample = evaluateArchetypeLandCornerElevationSample(
                shiftedDirection, snowyCheckContext, pillarWeights, 1.0, 1.0);
            const ArchetypeLandCornerElevationSample secondSample = evaluateArchetypeLandCornerElevationSample(
                shiftedDirection, snowyCheckContext, pillarWeights, 1.0, 1.0);
            if (!firstSample.valid || firstSample.solidBedElevationMeters != secondSample.solidBedElevationMeters ||
                firstSample.threeDimensionalDetailAmplitudeMeters !=
                    secondSample.threeDimensionalDetailAmplitudeMeters) {
                std::fprintf(stderr,
                             "[FAIL] TerrainArchetypeTests: JointedArenitePillarField determinism/invariants failed\n");
                return false;
            }
            const double reliefDeltaMeters = firstSample.solidBedElevationMeters - snowyCheckContext.elevationMeters;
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

    // 3. Sandstone shaft, rusty ironstone ledge, mossy chasm floor, and barren-world desert quartz sand fallback.
    const terrainArchetypes::detail::JointedArenitePointSample shaftPoint{
        .chasmFloorElevationOffsetMeters = 10.0, .heightAboveChasmFloorMeters = 36.0, .pillarWallMask = 1.0};
    double bestIronstoneHeight = 36.0, bestSandstoneHeight = 36.0;
    float maxPhase = -10.0f, brightestSandstoneGreen = -1.0f;
    for (int heightMeters = 18; heightMeters <= 56; ++heightMeters) {
        const auto probeMatter = terrainArchetypes::detail::projectJointedAreniteSurfaceMatter(
            makeRadialQueryPosition(pillarContext, 10.0 + heightMeters),
            pillarContext.elevationMeters + 10.0 + heightMeters, 0.28, shaftPoint, pillarContext);
        if (probeMatter.stratigraphicBandPhase > maxPhase) {
            maxPhase = probeMatter.stratigraphicBandPhase;
            bestIronstoneHeight = static_cast<double>(heightMeters);
        }
        if (probeMatter.stratigraphicBandPhase < 0.45f && probeMatter.linearAlbedoRgb.g > brightestSandstoneGreen) {
            brightestSandstoneGreen = probeMatter.linearAlbedoRgb.g;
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
    if (!(sandstoneMatter.primaryMatterClass == surfaceExplorer::surfaceMatterClassSandstoneSedimentary &&
          sandstoneMatter.linearAlbedoRgb.r > sandstoneMatter.linearAlbedoRgb.b + 0.045f &&
          ironstoneMatter.linearAlbedoRgb.g < sandstoneMatter.linearAlbedoRgb.g - 0.03f &&
          ironstoneMatter.linearAlbedoRgb.r * sandstoneMatter.linearAlbedoRgb.b >
              sandstoneMatter.linearAlbedoRgb.r * ironstoneMatter.linearAlbedoRgb.b * 1.15f &&
          mossyFloorMatter.primaryMatterClass == surfaceExplorer::surfaceMatterClassOrganicTurfMoss &&
          mossyFloorMatter.linearAlbedoRgb.g > mossyFloorMatter.linearAlbedoRgb.r &&
          barrenFloorMatter.primaryMatterClass == surfaceExplorer::surfaceMatterClassSandAeolian &&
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
