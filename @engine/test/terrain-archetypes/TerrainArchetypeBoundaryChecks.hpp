#pragma once

#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalRegionalArchetypeScoring.hpp"

#include <cstdio>
#include <string>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyZeroFallbackBoundaryTransitions(double shiftedSeaLevelMeters) {
    using namespace terrainArchetypes;

    const auto makeShiftedBase = [&](double elevationAboveSeaLevelMeters) noexcept {
        WorldArchetypeContext context{};
        context.unitDirection = core::normalizeVector(core::Vector3Double{0.54, 0.62, 0.57});
        context.planetRadiusMeters = defaultPlanetRadiusMeters;
        context.seaLevelReferenceMeters = shiftedSeaLevelMeters;
        context.elevationMeters = shiftedSeaLevelMeters + elevationAboveSeaLevelMeters;
        context.solidSeabedElevationMeters = context.elevationMeters;
        context.worldPositionMeters = makeRadialQueryPosition(context, 0.0);
        context.crustalTotalThicknessMeters = 48'000.0;
        context.planetSeed = 42U;
        return context;
    };

    // 1. Shallow coastal shoreline transition (0.05..0.45 m depth) on both bare seabed and forested shore -> 0
    // Fallback.
    for (const double depthMeters : {0.05, 0.12, 0.25, 0.45}) {
        WorldArchetypeContext bareShore = makeShiftedBase(-depthMeters);
        bareShore.waterDepthMeters = depthMeters;
        bareShore.hasWater = true;
        bareShore.surfaceTemperatureKelvin = 289.0;
        const RegionalArchetypeWeights bareWeights = evaluateRegionalArchetype(bareShore);
        if (bareWeights.isFallback || bareWeights.primaryIdentifier != ArchetypeIdentifier::LiquidWaterOcean ||
            bareWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)] > 1.0e-5f) {
            std::fprintf(stderr, "[FAIL] BoundaryChecks: bare shallow shoreline (%.2f m) fell back (%s)\n", depthMeters,
                         std::string(archetypeIdentifierStableKey(bareWeights.primaryIdentifier)).c_str());
            return false;
        }

        WorldArchetypeContext woodedShore = bareShore;
        woodedShore.vegetationCarbonKilogramsPerSquareMeter = 4.0;
        woodedShore.soilThicknessMeters = 1.0;
        woodedShore.budykoAridityIndex = 0.70;
        const RegionalArchetypeWeights woodedWeights = evaluateRegionalArchetype(woodedShore);
        if (woodedWeights.isFallback ||
            woodedWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)] > 1.0e-5f) {
            std::fprintf(stderr, "[FAIL] BoundaryChecks: wooded shallow shoreline (%.2f m) fell back\n", depthMeters);
            return false;
        }
    }

    // 2. Glacial-boreal freeze-line margin (272.5..273.4 K) -> 0 Fallback for both icefield and boreal forest.
    for (const double temperatureKelvin : {272.5, 273.0, 273.4}) {
        WorldArchetypeContext iceMargin = makeShiftedBase(180.0);
        iceMargin.surfaceTemperatureKelvin = temperatureKelvin;
        iceMargin.surfaceIceFraction = 0.65;
        iceMargin.glacialErosionDepthMeters = 45.0;
        if (evaluateRegionalArchetype(iceMargin).primaryIdentifier != ArchetypeIdentifier::GlacialCryosphereTrough) {
            std::fprintf(stderr, "[FAIL] BoundaryChecks: glacial margin at %.1f K fell back\n", temperatureKelvin);
            return false;
        }

        WorldArchetypeContext borealMargin = makeShiftedBase(180.0);
        borealMargin.surfaceTemperatureKelvin = temperatureKelvin;
        borealMargin.vegetationCarbonKilogramsPerSquareMeter = 2.4;
        borealMargin.soilThicknessMeters = 0.75;
        borealMargin.budykoAridityIndex = 0.65;
        if (evaluateRegionalArchetype(borealMargin).primaryIdentifier != ArchetypeIdentifier::HumusCanopyFloor) {
            std::fprintf(stderr, "[FAIL] BoundaryChecks: boreal margin at %.1f K fell back\n", temperatureKelvin);
            return false;
        }
    }

    // 3. Mature lowland rainforest sitting over a thick lithified sedimentary basin (including stripped mineral soil).
    for (const double elevationAboveSeaLevel : {52.0, 240.0}) {
        WorldArchetypeContext basinForest = makeShiftedBase(elevationAboveSeaLevel);
        basinForest.surfaceTemperatureKelvin = 306.0;
        basinForest.coarseSiliciclasticThicknessMeters = 200.0;
        basinForest.fineSiliciclasticThicknessMeters = 330.0;
        basinForest.carbonateThicknessMeters = 250.0;
        basinForest.carbonateFraction = 0.12;
        basinForest.sedimentLithificationFraction = 0.95;
        basinForest.poreMoistureFraction = 0.99;
        basinForest.vegetationCarbonKilogramsPerSquareMeter = 12.0;
        basinForest.soilThicknessMeters = elevationAboveSeaLevel < 100.0 ? 0.0 : 1.8;
        basinForest.budykoAridityIndex = 0.38;
        const RegionalArchetypeWeights forestWeights = evaluateRegionalArchetype(basinForest);
        if (forestWeights.isFallback || forestWeights.primaryIdentifier != ArchetypeIdentifier::HumusCanopyFloor) {
            std::fprintf(stderr, "[FAIL] BoundaryChecks: lowland basin forest at +%.0f m a.s.l. got %s\n",
                         elevationAboveSeaLevel,
                         std::string(archetypeIdentifierStableKey(forestWeights.primaryIdentifier)).c_str());
            return false;
        }
    }

    // 4. Hyper-arid sedimentary/carbonate desert with high deep crustal pore fluid -> StratifiedFluvialIncision.
    WorldArchetypeContext aridDesert = makeShiftedBase(182.0);
    aridDesert.surfaceTemperatureKelvin = 298.0;
    aridDesert.coarseSiliciclasticThicknessMeters = 350.0;
    aridDesert.fineSiliciclasticThicknessMeters = 568.0;
    aridDesert.carbonateThicknessMeters = 488.0;
    aridDesert.carbonateFraction = 0.68;
    aridDesert.sedimentLithificationFraction = 0.93;
    aridDesert.poreMoistureFraction = 0.99;
    aridDesert.budykoAridityIndex = 4.84;
    aridDesert.runoffDischargeCubicMetersPerSecond = 60.0;
    if (evaluateRegionalArchetype(aridDesert).primaryIdentifier != ArchetypeIdentifier::StratifiedFluvialIncision) {
        std::fprintf(stderr, "[FAIL] BoundaryChecks: hyper-arid desert misclassified\n");
        return false;
    }

    // 5. Dry endorheic basin below sea level (-80 m a.s.l.) & hot arid cratered highland (+420 m a.s.l.).
    WorldArchetypeContext dryBasin = makeShiftedBase(-80.0);
    dryBasin.surfaceTemperatureKelvin = 304.0;
    dryBasin.coarseSiliciclasticThicknessMeters = 120.0;
    dryBasin.fineSiliciclasticThicknessMeters = 110.0;
    dryBasin.sedimentLithificationFraction = 0.85;
    dryBasin.budykoAridityIndex = 3.2;
    if (evaluateRegionalArchetype(dryBasin).primaryIdentifier != ArchetypeIdentifier::StratifiedFluvialIncision) {
        std::fprintf(stderr, "[FAIL] BoundaryChecks: dry endorheic basin fell back\n");
        return false;
    }

    WorldArchetypeContext hotCrater = makeShiftedBase(420.0);
    hotCrater.surfaceTemperatureKelvin = 325.0;
    hotCrater.crustalTotalThicknessMeters = 29'500.0;
    hotCrater.brittleDamage = 0.82;
    hotCrater.poreMoistureFraction = 0.02;
    hotCrater.budykoAridityIndex = 8.0;
    if (evaluateRegionalArchetype(hotCrater).primaryIdentifier != ArchetypeIdentifier::BolideImpactField) {
        std::fprintf(stderr, "[FAIL] BoundaryChecks: hot arid cratered highland misclassified\n");
        return false;
    }

    // 6. C1 monotonic continuity for CarbonateCascadeTerrace across carbonateThicknessMeters == 12.0 m at
    //    carbonateFraction == 0.68 (zero step drop across 11.9 -> 12.0 -> 12.1 -> 24.0 m) and sub-sea-level dry-basin
    //    C1 zero-value guards at -500 m (StratifiedFluvialIncision) and -250 m (HumusCanopyFloor).
    double previousCarbonateAffinity = -1.0;
    for (const double thicknessMeters : {11.9, 12.0, 12.1, 24.0}) {
        WorldArchetypeContext carbonateSlope = makeShiftedBase(280.0);
        carbonateSlope.surfaceTemperatureKelvin = 292.0;
        carbonateSlope.carbonateFraction = 0.68;
        carbonateSlope.carbonateThicknessMeters = thicknessMeters;
        carbonateSlope.poreMoistureFraction = 0.45;
        carbonateSlope.budykoAridityIndex = 0.85;
        carbonateSlope.runoffDischargeCubicMetersPerSecond = 25.0;
        const auto affinities = terrainArchetypes::detail::evaluateRegionalArchetypeAffinities(carbonateSlope, {});
        const double carbonateAffinity =
            affinities[archetypeIdentifierIndex(ArchetypeIdentifier::CarbonateCascadeTerrace)];
        const RegionalArchetypeWeights weights = evaluateRegionalArchetype(carbonateSlope);
        if (weights.primaryIdentifier != ArchetypeIdentifier::CarbonateCascadeTerrace || carbonateAffinity < 0.80 ||
            carbonateAffinity + 1.0e-12 < previousCarbonateAffinity) {
            std::fprintf(stderr, "[FAIL] BoundaryChecks: carbonate continuity broke at %.1f m (affinity=%.6f)\n",
                         thicknessMeters, carbonateAffinity);
            return false;
        }
        previousCarbonateAffinity = carbonateAffinity;
    }

    WorldArchetypeContext stratifiedCutoff = dryBasin;
    stratifiedCutoff.elevationMeters = shiftedSeaLevelMeters - 500.0;
    WorldArchetypeContext humusCutoff = makeShiftedBase(-250.0);
    humusCutoff.surfaceTemperatureKelvin = 295.0;
    humusCutoff.vegetationCarbonKilogramsPerSquareMeter = 4.0;
    humusCutoff.soilThicknessMeters = 1.0;
    humusCutoff.budykoAridityIndex = 0.70;
    if (terrainArchetypes::detail::evaluateRegionalArchetypeAffinities(
            stratifiedCutoff, {})[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)] != 0.0 ||
        terrainArchetypes::detail::evaluateRegionalArchetypeAffinities(
            humusCutoff, {})[archetypeIdentifierIndex(ArchetypeIdentifier::HumusCanopyFloor)] != 0.0) {
        std::fprintf(stderr, "[FAIL] BoundaryChecks: sub-sea-level dry-basin C1 cutoff is non-zero\n");
        return false;
    }

    return true;
}

} // namespace derivean::engine::test::detail
