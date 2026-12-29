#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyStratifiedFluvialIncisionArchetype(
    const simulation::planetColumns::PlanetColumns& baseColumns, core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    // 1. Classification contract: thick lithified sedimentary plateau -> StratifiedFluvialIncision; high mountains ->
    //    OrogenicFoldBelt; thin unlithified lowland -> Fallback.
    WorldArchetypeContext plateauContext{};
    plateauContext.unitDirection = core::normalizeVector(core::Vector3Double{0.60, 0.48, 0.64});
    plateauContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    plateauContext.elevationMeters = 1'150.0;
    plateauContext.solidSeabedElevationMeters = 1'150.0;
    plateauContext.worldPositionMeters = makeRadialQueryPosition(plateauContext, 0.0);
    plateauContext.crustalTotalThicknessMeters = 35'000.0;
    plateauContext.brittleDamage = 0.04;
    plateauContext.localSlopeGradient = 0.01;
    plateauContext.surfaceTemperatureKelvin = 296.0;
    plateauContext.coarseSiliciclasticThicknessMeters = 165.0;
    plateauContext.fineSiliciclasticThicknessMeters = 135.0;
    plateauContext.carbonateThicknessMeters = 95.0;
    plateauContext.sedimentLithificationFraction = 0.88;
    plateauContext.felsicFraction = 0.68;
    plateauContext.basaltFraction = 0.24;
    plateauContext.carbonateFraction = 0.08;
    plateauContext.budykoAridityIndex = 2.4;
    plateauContext.runoffDischargeCubicMetersPerSecond = 85.0;
    plateauContext.vegetationCarbonKilogramsPerSquareMeter = 0.14;
    plateauContext.planetSeed = 202604U;
    plateauContext.columnIndex = 42U;

    const RegionalArchetypeWeights plateauWeights = evaluateRegionalArchetype(plateauContext);
    WorldArchetypeContext highMountainContext = plateauContext;
    highMountainContext.elevationMeters = 2'350.0;
    highMountainContext.crustalTotalThicknessMeters = 48'000.0;
    highMountainContext.brittleDamage = 0.45;
    highMountainContext.localSlopeGradient = 0.15;
    const RegionalArchetypeWeights mountainWeights = evaluateRegionalArchetype(highMountainContext);

    WorldArchetypeContext unlithifiedContext = plateauContext;
    unlithifiedContext.coarseSiliciclasticThicknessMeters = 4.0;
    unlithifiedContext.fineSiliciclasticThicknessMeters = 4.0;
    unlithifiedContext.carbonateThicknessMeters = 2.0;
    unlithifiedContext.sedimentLithificationFraction = 0.15;
    const RegionalArchetypeWeights unlithifiedWeights = evaluateRegionalArchetype(unlithifiedContext);

    if (plateauWeights.primaryIdentifier != ArchetypeIdentifier::StratifiedFluvialIncision ||
        plateauWeights.isFallback || mountainWeights.primaryIdentifier != ArchetypeIdentifier::OrogenicFoldBelt ||
        unlithifiedWeights.primaryIdentifier != ArchetypeIdentifier::Fallback) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: StratifiedFluvialIncision regional classification failed\n");
        return false;
    }

    // 2. Layer-cake differential erosion profile: sheer escarpment cliffs >> broad basal shale bench slope, and flat
    //    plateau top outside incised zones.
    const double precipiceSlope =
        (terrainArchetypes::detail::evaluateStratifiedDifferentialErosionDepthMeters(0.38, 1.0, 585.0) -
         terrainArchetypes::detail::evaluateStratifiedDifferentialErosionDepthMeters(0.44, 1.0, 585.0)) /
        0.06;
    const double basalBenchSlope =
        (terrainArchetypes::detail::evaluateStratifiedDifferentialErosionDepthMeters(0.20, 1.0, 585.0) -
         terrainArchetypes::detail::evaluateStratifiedDifferentialErosionDepthMeters(0.34, 1.0, 585.0)) /
        0.14;
    const double plateauTopDepth =
        terrainArchetypes::detail::evaluateStratifiedDifferentialErosionDepthMeters(0.95, 1.0, 585.0);
    if (!(precipiceSlope > 4.5 * basalBenchSlope && basalBenchSlope > 50.0 && plateauTopDepth < 1.0e-6)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: differential erosion staircase invalid (cliff=%.1f bench=%.1f)\n",
                     precipiceSlope, basalBenchSlope);
        return false;
    }

    // 3. Rim-to-gorge incision depth (> 400 m) across a 10 km transect + bitwise determinism on repeat evaluation.
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(plateauContext.unitDirection, eastTangent, northTangent);
    double minimumReliefMeters = std::numeric_limits<double>::infinity();
    double maximumReliefMeters = -std::numeric_limits<double>::infinity();
    for (int offsetNorth = -5'000; offsetNorth <= 5'000; offsetNorth += 500) {
        for (int offsetEast = -5'000; offsetEast <= 5'000; offsetEast += 500) {
            const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
                plateauContext.unitDirection,
                core::addVectors(
                    core::scaleVector(eastTangent, static_cast<double>(offsetEast) / plateauContext.planetRadiusMeters),
                    core::scaleVector(northTangent,
                                      static_cast<double>(offsetNorth) / plateauContext.planetRadiusMeters))));
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, plateauContext.planetRadiusMeters + plateauContext.elevationMeters);
            const LocalFeatureArchetypeResult firstSample = evaluateLocalFeatureArchetype(
                queryPoint, plateauContext, plateauWeights,
                ArchetypeLodContext{.lodLevel = 4U, .tileEdgeMeters = 256.0, .horizontalFilterWidthMeters = 4.0});
            const LocalFeatureArchetypeResult secondSample = evaluateLocalFeatureArchetype(
                queryPoint, plateauContext, plateauWeights,
                ArchetypeLodContext{.lodLevel = 4U, .tileEdgeMeters = 256.0, .horizontalFilterWidthMeters = 4.0});
            if (firstSample != secondSample) {
                std::fprintf(stderr,
                             "[FAIL] TerrainArchetypeTests: StratifiedFluvialIncision evaluation not deterministic\n");
                return false;
            }
            const double reliefDeltaMeters = -firstSample.volume.signedDistanceMeters;
            minimumReliefMeters = std::min(minimumReliefMeters, reliefDeltaMeters);
            maximumReliefMeters = std::max(maximumReliefMeters, reliefDeltaMeters);
        }
    }
    if (!((maximumReliefMeters - minimumReliefMeters) > 450.0 && minimumReliefMeters < 35.0 &&
          maximumReliefMeters > 480.0)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: StratifiedFluvialIncision depth span invalid [%.1f, %.1f] m\n",
                     minimumReliefMeters, maximumReliefMeters);
        return false;
    }

    // 4. Band A 3D overhanging strata cornices: active on steep Band A cliffs, zero on flat rim and Band B/C filter.
    const double caprockRimElevationMeters =
        plateauContext.elevationMeters +
        585.0 * terrainArchetypes::detail::computeStratifiedIncisionVigor(plateauContext);
    double maximumOverhangMagnitude = 0.0;
    for (int depthOffset = 40; depthOffset <= 300; depthOffset += 3) {
        const double cliffElevationMeters = caprockRimElevationMeters - static_cast<double>(depthOffset);
        const core::Vector3Double cliffPosition =
            core::scaleVector(plateauContext.unitDirection, plateauContext.planetRadiusMeters + cliffElevationMeters);
        const double deltaMeters = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
            cliffPosition, cliffElevationMeters, cliffElevationMeters, plateauContext, plateauWeights, 0.5);
        maximumOverhangMagnitude = std::max(maximumOverhangMagnitude, std::abs(deltaMeters));
    }
    const core::Vector3Double rimPosition =
        core::scaleVector(plateauContext.unitDirection, plateauContext.planetRadiusMeters + caprockRimElevationMeters);
    const double rimDelta = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
        rimPosition, caprockRimElevationMeters, caprockRimElevationMeters, plateauContext, plateauWeights, 0.5);
    const double coarseCliffElevationMeters = caprockRimElevationMeters - 260.0;
    const core::Vector3Double coarseCliffPosition =
        core::scaleVector(plateauContext.unitDirection, plateauContext.planetRadiusMeters + coarseCliffElevationMeters);
    const double coarseBandDelta = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
        coarseCliffPosition, coarseCliffElevationMeters, coarseCliffElevationMeters, plateauContext, plateauWeights,
        12.0);
    if (!(maximumOverhangMagnitude > 1.0 && maximumOverhangMagnitude <= 4.8 && std::abs(rimDelta) < 1.0e-6 &&
          std::abs(coarseBandDelta) < 1.0e-6)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: StratifiedFluvialIncision 3D cornice gate failed "
                     "(max=%.2f rim=%.3f coarse=%.3f)\n",
                     maximumOverhangMagnitude, rimDelta, coarseBandDelta);
        return false;
    }

    // 5. Horizontal color stratification: pale cream rim cliff -> iron-red precipice -> dark crystalline gorge walls.
    const auto sampleHorizonColor = [&](double depthMeters, double upwardCosine) {
        const double elevationMeters = caprockRimElevationMeters - depthMeters;
        const core::Vector3Double position =
            core::scaleVector(plateauContext.unitDirection, plateauContext.planetRadiusMeters + elevationMeters);
        return evaluateArchetypeThreeDimensionalSurfaceMatter(position, elevationMeters, elevationMeters, eastTangent,
                                                              upwardCosine, plateauContext, plateauWeights, 0.5);
    };
    const ArchetypeThreeDimensionalDetailSample rimCliffMatter = sampleHorizonColor(45.0, 0.45);
    const ArchetypeThreeDimensionalDetailSample redPrecipiceMatter = sampleHorizonColor(265.0, 0.45);
    const ArchetypeThreeDimensionalDetailSample basalBenchMatter = sampleHorizonColor(395.0, 0.94);
    const ArchetypeThreeDimensionalDetailSample innerGorgeMatter = sampleHorizonColor(515.0, 0.45);
    const bool stratigraphyValid = rimCliffMatter.hasMaterialOverride && redPrecipiceMatter.hasMaterialOverride &&
                                   basalBenchMatter.hasMaterialOverride && innerGorgeMatter.hasMaterialOverride &&
                                   rimCliffMatter.linearAlbedoRgb.g > redPrecipiceMatter.linearAlbedoRgb.g + 0.12f &&
                                   redPrecipiceMatter.linearAlbedoRgb.r > redPrecipiceMatter.linearAlbedoRgb.b * 1.8f &&
                                   basalBenchMatter.linearAlbedoRgb.r > innerGorgeMatter.linearAlbedoRgb.r + 0.08f &&
                                   innerGorgeMatter.linearAlbedoRgb.r < 0.22f;
    if (!stratigraphyValid) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: StratifiedFluvialIncision color banding failed "
                     "(rimG=%.3f red=(%.3f,%.3f,%.3f) benchR=%.3f gorgeR=%.3f)\n",
                     rimCliffMatter.linearAlbedoRgb.g, redPrecipiceMatter.linearAlbedoRgb.r,
                     redPrecipiceMatter.linearAlbedoRgb.g, redPrecipiceMatter.linearAlbedoRgb.b,
                     basalBenchMatter.linearAlbedoRgb.r, innerGorgeMatter.linearAlbedoRgb.r);
        return false;
    }

    // 6. Planet catalog pin selection lands StratifiedFluvialIncision pins on thick lithified sedimentary plateaus.
    auto plateauColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    plateauColumns->revision = baseColumns.revision + 35U;
    const std::uint32_t totalColumns = plateauColumns->columnCount();
    std::uint32_t expectedBestColumn = 0U;
    double highestSedimentThicknessMeters = -1.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < totalColumns; ++columnIndex) {
        const double areaSquareMeters = std::max(plateauColumns->grid->cellAreasSquareMeters[columnIndex], 1.0);
        const double coordinateX = plateauColumns->grid->cellDirections[columnIndex].coordinateX;
        const double coordinateY = plateauColumns->grid->cellDirections[columnIndex].coordinateY;
        plateauColumns->surfaceTemperatureKelvin[columnIndex] = 295.0;
        plateauColumns->surfaceLiquidFraction[columnIndex] = 0.0;
        plateauColumns->waterMassKilograms[columnIndex] = 0.0;
        plateauColumns->crustalTotalThicknessMeters[columnIndex] = 34'000.0;
        plateauColumns->brittleDamage[columnIndex] = 0.03;
        const bool isPlateauBand = coordinateY > -0.35 && coordinateY < 0.35;
        plateauColumns->elevationMeters[columnIndex] = isPlateauBand ? 950.0 : 40.0;
        const double coarseThickness =
            isPlateauBand ? (100.0 + 120.0 * (0.35 - std::abs(coordinateY)) + 80.0 * std::max(0.0, coordinateX)) : 0.0;
        plateauColumns->coarseSiliciclasticMassKilograms[columnIndex] =
            areaSquareMeters * simulation::planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter *
            coarseThickness;
        plateauColumns->fineSiliciclasticMassKilograms[columnIndex] =
            areaSquareMeters * simulation::planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter *
            (isPlateauBand ? 70.0 : 0.0);
        plateauColumns->sedimentLithificationFraction[columnIndex] = isPlateauBand ? 0.90 : 0.0;
        if (isPlateauBand && coarseThickness > highestSedimentThicknessMeters) {
            highestSedimentThicknessMeters = coarseThickness;
            expectedBestColumn = columnIndex;
        }
    }
    const PlanetArchetypeCatalog catalogSingle =
        buildPlanetArchetypeCatalog(*plateauColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, nullptr);
    const PlanetArchetypeCatalog catalogFour =
        buildPlanetArchetypeCatalog(*plateauColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, &fourThreadQueue);
    const auto& canyonSummary =
        catalogSingle.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)];
    bool sawTopPlateauPin = false;
    for (const PlanetArchetypePin& pin : catalogSingle.pins) {
        if (pin.identifier == ArchetypeIdentifier::StratifiedFluvialIncision && pin.columnIndex == expectedBestColumn) {
            sawTopPlateauPin = true;
        }
    }
    if (!(catalogSingle == catalogFour && canyonSummary.columnCount > 0U && canyonSummary.pinCount >= 1U &&
          sawTopPlateauPin)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: StratifiedFluvialIncision catalog pin selection failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
