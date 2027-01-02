// Regression checks for Issue #869 (cohesive suite, 329 lines): continuous 12-channel per-cell operator-space
// blending (zero binary jumps, bit-identical overlap halo across adjacent 10 km tiles, 1T==NT determinism),
// reachability of all planetary mechanisms (soluble towers, exfoliation domes, piedmont fans, arid flash-flood rills,
// fluvial terraces, coastal beach<->cliff, submerged glacial troughs, moraine/kettle plains, dip-scarp ridges,
// impact basins, effusive fissures, fault gorges, deep-erg megadunes), and honest local [I] inspector classification.
#pragma once

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/fn/CompilePlanetaryMesoTileRecipe.hpp"
#include "meso-evolution/fn/EvaluatePlanetaryOperatorWeights.hpp"
#include "meso-evolution/fn/InspectLiveMesoRecipe.hpp"
#include "meso-evolution/fn/SamplePlanetaryMesoSeedGrid.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace derivean::terrain::test::detail {

[[nodiscard]] inline std::array<float, 12U> flattenOperatorWeights(
    const meso_evolution::PlanetaryOperatorWeightsSample& sample) noexcept {
    return {
        sample.hydraulicWeight,
        sample.talusWeight,
        sample.glacialWeight,
        sample.aeolianWeight,
        sample.coastalWeight,
        sample.effusiveWeight,
        sample.solubleDissolutionWeight,
        sample.massWastingWeight,
        sample.exfoliationWeight,
        sample.cryogenicOrMoraineWeight,
        sample.piedmontFanAndTerraceWeight,
        sample.structuralDipOrAnchorWeight,
    };
}

[[nodiscard]] inline bool checkContinuousOperatorBlendingNoBinaryJumps() {
    using namespace meso_evolution;
    PlanetaryOperatorWeightInputs base{};
    base.heightAboveSeaLevelMeters = 280.0;
    base.hasPlanetaryStandingWater = true;
    base.slopeMagnitude = 0.22;
    base.localReliefMeters = 320.0;
    base.surfaceTemperatureKelvin = 282.0;
    base.budykoAridityIndex = 1.4;
    base.runoffDischargeCubicMetersPerSecond = 8.0;
    base.precipitationRateMetersPerSecond = 3.0e-8;
    base.snowMassKilogramsPerSquareMeter = 120.0;
    base.glacialErosionDepthMeters = 10.0;
    base.poreMoistureFraction = 0.28;
    base.soilThicknessMeters = 1.2;
    base.coarseSiliciclasticThicknessMeters = 12.0;
    base.fineSiliciclasticThicknessMeters = 14.0;
    base.carbonateThicknessMeters = 22.0;
    base.sedimentLithificationFraction = 0.45;
    base.felsicFraction = 0.45;
    base.carbonateFraction = 0.35;
    base.brittleDamage = 0.35;
    base.absoluteStrainRatePerSecond = 1.2e-15;
    base.crustalThicknessMeters = 40'000.0;
    base.significantWaveHeightMeters = 1.8;
    base.windSpeedMetersPerSecond = 7.5;
    base.bedrockHardnessHint = 0.62;
    base.footslopeApronWeight = 0.55;
    base.channelBenchWeight = 0.45;
    base.valleyFloorWeight = 0.40;
    base.drainageChannelProximity = 0.50;

    float maximumAdjacentStep = 0.0F;
    auto sweepAndCheck = [&](auto mutator) -> bool {
        std::array<float, 12U> previous{};
        for (int stepIndex = 0; stepIndex <= 300; ++stepIndex) {
            PlanetaryOperatorWeightInputs probe = base;
            mutator(probe, static_cast<double>(stepIndex) / 300.0);
            const std::array<float, 12U> values = flattenOperatorWeights(evaluatePlanetaryOperatorWeights(probe));
            for (const float weight : values) {
                if (!std::isfinite(weight) || weight < 0.0F || weight > 1.0F) {
                    return false;
                }
            }
            if (stepIndex > 0) {
                for (std::size_t channel = 0U; channel < 12U; ++channel) {
                    maximumAdjacentStep = std::max(maximumAdjacentStep, std::abs(values[channel] - previous[channel]));
                }
            }
            previous = values;
        }
        return true;
    };

    const bool sweepsValid = sweepAndCheck([](PlanetaryOperatorWeightInputs& inputs, double fraction) {
                                 inputs.surfaceTemperatureKelvin = 248.0 + fraction * 60.0;
                             }) &&
                             sweepAndCheck([](PlanetaryOperatorWeightInputs& inputs, double fraction) {
                                 inputs.budykoAridityIndex = 0.3 + fraction * 5.2;
                             }) &&
                             sweepAndCheck([](PlanetaryOperatorWeightInputs& inputs, double fraction) {
                                 inputs.carbonateFraction = fraction * 0.90;
                                 inputs.carbonateThicknessMeters = fraction * 60.0;
                             }) &&
                             sweepAndCheck([](PlanetaryOperatorWeightInputs& inputs, double fraction) {
                                 inputs.slopeMagnitude = fraction * 0.80;
                                 inputs.heightAboveSeaLevelMeters = -80.0 + fraction * 300.0;
                             });

    if (!sweepsValid || maximumAdjacentStep > 0.14F) {
        std::fprintf(stderr, "[FAIL] OperatorSpaceContinuity: valid=%d maxAdjacentStep=%.4f (<=0.14)\n",
                     sweepsValid ? 1 : 0, maximumAdjacentStep);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool checkAllPlanetaryMechanismsReachableAndInspectorHonest() {
    using namespace meso_evolution;
    const PlanetaryMesoTileKey tileKey{.tileEastIndex = 0, .tileSouthIndex = 0, .planetSeed = 42U};

    // 1. Soluble towers reachable below old 42% carbonate tile-mean cutoff.
    PlanetaryOperatorWeightInputs solubleInputs{};
    solubleInputs.heightAboveSeaLevelMeters = 260.0;
    solubleInputs.hasPlanetaryStandingWater = true;
    solubleInputs.slopeMagnitude = 0.08;
    solubleInputs.surfaceTemperatureKelvin = 292.0;
    solubleInputs.budykoAridityIndex = 0.72;
    solubleInputs.poreMoistureFraction = 0.32;
    solubleInputs.carbonateFraction = 0.34;
    solubleInputs.carbonateThicknessMeters = 28.0;
    const PlanetaryOperatorWeightsSample solubleWeights = evaluatePlanetaryOperatorWeights(solubleInputs);

    // 2. Batholith exfoliation domes on hard felsic uplands.
    PlanetaryOperatorWeightInputs exfoliationInputs{};
    exfoliationInputs.heightAboveSeaLevelMeters = 920.0;
    exfoliationInputs.slopeMagnitude = 0.24;
    exfoliationInputs.felsicFraction = 0.78;
    exfoliationInputs.bedrockHardnessHint = 0.80;
    exfoliationInputs.crustalThicknessMeters = 46'000.0;
    const PlanetaryOperatorWeightsSample exfoliationWeights = evaluatePlanetaryOperatorWeights(exfoliationInputs);

    // 3. Arid soft fine-siliciclastic flash-flood rills (NOT shut off when aridity > 1.8!) & piedmont fans.
    PlanetaryOperatorWeightInputs aridRillInputs{};
    aridRillInputs.heightAboveSeaLevelMeters = 360.0;
    aridRillInputs.hasPlanetaryStandingWater = true;
    aridRillInputs.slopeMagnitude = 0.20;
    aridRillInputs.surfaceTemperatureKelvin = 296.0;
    aridRillInputs.budykoAridityIndex = 2.6;
    aridRillInputs.fineSiliciclasticThicknessMeters = 26.0;
    aridRillInputs.sedimentLithificationFraction = 0.12;
    aridRillInputs.footslopeApronWeight = 0.78;
    aridRillInputs.enclosedBasinWeight = 0.65;
    const PlanetaryOperatorWeightsSample aridRillWeights = evaluatePlanetaryOperatorWeights(aridRillInputs);

    // 4. Stepped fluvial terraces + broad valley flattening (up to 0.72, above legacy 0.26 cap).
    PlanetaryOperatorWeightInputs terraceInputs{};
    terraceInputs.heightAboveSeaLevelMeters = 140.0;
    terraceInputs.hasPlanetaryStandingWater = true;
    terraceInputs.slopeMagnitude = 0.05;
    terraceInputs.surfaceTemperatureKelvin = 287.0;
    terraceInputs.budykoAridityIndex = 0.85;
    terraceInputs.runoffDischargeCubicMetersPerSecond = 24.0;
    terraceInputs.channelBenchWeight = 0.85;
    terraceInputs.valleyFloorWeight = 0.80;
    terraceInputs.drainageChannelProximity = 0.82;
    const PlanetaryOperatorWeightsSample terraceWeights = evaluatePlanetaryOperatorWeights(terraceInputs);

    // 5. Thawed glacial moraine/kettle plain (#702) + submerged cold-coast glacial trough (#675).
    PlanetaryOperatorWeightInputs moraineInputs{};
    moraineInputs.heightAboveSeaLevelMeters = 120.0;
    moraineInputs.hasPlanetaryStandingWater = true;
    moraineInputs.slopeMagnitude = 0.04;
    moraineInputs.surfaceTemperatureKelvin = 278.5;
    moraineInputs.glacialErosionDepthMeters = 16.0;
    const PlanetaryOperatorWeightsSample moraineWeights = evaluatePlanetaryOperatorWeights(moraineInputs);

    PlanetaryOperatorWeightInputs coldCoastInputs{};
    coldCoastInputs.heightAboveSeaLevelMeters = -35.0;
    coldCoastInputs.hasPlanetaryStandingWater = true;
    coldCoastInputs.slopeMagnitude = 0.36;
    coldCoastInputs.localReliefMeters = 720.0;
    coldCoastInputs.surfaceTemperatureKelvin = 260.0;
    coldCoastInputs.snowMassKilogramsPerSquareMeter = 280.0;
    coldCoastInputs.glacialErosionDepthMeters = 24.0;
    coldCoastInputs.significantWaveHeightMeters = 2.4;
    const PlanetaryOperatorWeightsSample coldCoastWeights = evaluatePlanetaryOperatorWeights(coldCoastInputs);

    // 6. Dip-scarp ridges (#673), preserved multi-ring impact basin (#679), effusive fissure (#677), fault gorge, erg.
    PlanetaryTilePhysicalSummary richSummary{};
    richSummary.hasPerCellOperatorWeightMaps = true;
    richSummary.hasPlanetaryStandingWater = true;
    richSummary.subaerialAreaFraction = 0.85F;
    richSummary.shorelineCrossingFraction = 0.14F;
    richSummary.meanElevationMeters = 480.0F;
    richSummary.elevationReliefMeters = 1100.0F;
    richSummary.meanSlopeGradient = 0.24F;
    richSummary.maximumSlopeGradient = 0.72F;
    richSummary.meanSurfaceTemperatureKelvin = 284.0F;
    richSummary.minimumSurfaceTemperatureKelvin = 262.0F;
    richSummary.meanBudykoAridityIndex = 1.6F;
    richSummary.meanSiliciclasticThicknessMeters = 42.0F;
    richSummary.meanSedimentLithificationFraction = 0.78F;
    richSummary.meanOrogenicBeltEnvelope = 0.72F;
    richSummary.meanTectonicStrainRatePerSecond = 2.0e-15F;
    richSummary.meanBrittleDamage = 0.52F;
    richSummary.meanWatershedConvergence = 0.68F;
    richSummary.meanWaveHeightMeters = 2.2F;
    richSummary.maximumPreservedImpactBasinWeight = 0.82F;
    richSummary.maximumPreservedImpactBasinRadiusMeters = 9'200.0F;
    richSummary.maximumOperatorWeights = PlanetaryOperatorWeightsSample{
        .hydraulicWeight = 0.86F,
        .talusWeight = 0.72F,
        .glacialWeight = 0.76F,
        .aeolianWeight = 0.88F,
        .coastalWeight = 0.80F,
        .effusiveWeight = 0.74F,
        .solubleDissolutionWeight = 0.78F,
        .massWastingWeight = 0.76F,
        .exfoliationWeight = 0.70F,
        .cryogenicOrMoraineWeight = 0.68F,
        .piedmontFanAndTerraceWeight = 0.84F,
        .structuralDipOrAnchorWeight = 0.82F,
    };
    const MesoEvolutionRecipe richRecipe = compilePlanetaryMesoTileRecipe(richSummary, tileKey);
    const bool recipeMechanismsOk =
        richRecipe.usePerCellOperatorWeightMaps &&
        richRecipe.hydraulicErosionAndAlluvial.valleyFlatteningFactor >= 0.70F &&
        richRecipe.coastalAbrasionAndDrift.iterationCount >= 12U &&
        richRecipe.aeolianTransport.sandSupplyMeters >= 45.0F && richRecipe.impactBasinWeight >= 0.80F &&
        richRecipe.impactBasinRadiusMeters >= 9'000.0F && richRecipe.dipScarpAsymmetry > 0.10F &&
        richRecipe.submergedGlacialTroughDepthMeters > 40.0F && richRecipe.solubleTowerFactor > 0.20F &&
        richRecipe.faultGorgeScale > 0.20F;

    // 7. Honest [I] inspector: distinguish local soluble-tower pocket from local arid-erg pocket on the SAME tile!
    const auto hasOperator = [](const std::vector<engine::surfaceInspection::MesoOperatorInspection>& operators,
                                std::string_view operatorName) noexcept -> bool {
        return std::any_of(operators.begin(), operators.end(), [&](const auto& entry) {
            return entry.operatorName == operatorName;
        });
    };
    const auto solubleOperators = summarizeActiveMesoOperatorsAtPoint(richRecipe, solubleWeights);
    const MatchedCatalogMesoRecipe solubleMatch =
        matchNearestCatalogMesoRecipeAtPoint(richRecipe, solubleWeights, true);
    PlanetaryOperatorWeightsSample pureErgLocal{};
    pureErgLocal.aeolianWeight = 0.90F;
    const auto ergOperators = summarizeActiveMesoOperatorsAtPoint(richRecipe, pureErgLocal);
    const MatchedCatalogMesoRecipe ergMatch = matchNearestCatalogMesoRecipeAtPoint(richRecipe, pureErgLocal, true);
    const bool inspectorHonest =
        hasOperator(solubleOperators, "karstDissolution") && !hasOperator(solubleOperators, "aeolianTransport") &&
        hasOperator(ergOperators, "aeolianTransport") && !hasOperator(ergOperators, "karstDissolution") &&
        (solubleMatch.catalogSpecimenIdentifier != ergMatch.catalogSpecimenIdentifier);

    const bool passed = solubleWeights.solubleDissolutionWeight > 0.20F &&
                        exfoliationWeights.exfoliationWeight > 0.45F && aridRillWeights.hydraulicWeight > 0.35F &&
                        aridRillWeights.piedmontFanAndTerraceWeight > 0.40F &&
                        terraceWeights.piedmontFanAndTerraceWeight > 0.50F &&
                        moraineWeights.cryogenicOrMoraineWeight > 0.45F && coldCoastWeights.glacialWeight > 0.40F &&
                        coldCoastWeights.coastalWeight > 0.25F && recipeMechanismsOk && inspectorHonest;
    if (!passed) {
        std::fprintf(stderr,
                     "[FAIL] OperatorSpaceMechanisms: soluble=%.2f exfol=%.2f aridRill=%.2f piedmont=%.2f terrace=%.2f "
                     "moraine=%.2f coldCoastGlac=%.2f coldCoast=%.2f recipe=%d inspector=%d\n",
                     solubleWeights.solubleDissolutionWeight, exfoliationWeights.exfoliationWeight,
                     aridRillWeights.hydraulicWeight, aridRillWeights.piedmontFanAndTerraceWeight,
                     terraceWeights.piedmontFanAndTerraceWeight, moraineWeights.cryogenicOrMoraineWeight,
                     coldCoastWeights.glacialWeight, coldCoastWeights.coastalWeight, recipeMechanismsOk ? 1 : 0,
                     inspectorHonest ? 1 : 0);
    }
    return passed;
}

[[nodiscard]] inline bool checkOperatorWeightMapsHaloBitParityAndDeterminism() {
    using namespace engine::surfaceExplorer;
    using namespace meso_evolution;
    constexpr double planetRadiusMeters = 500'000.0;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
    std::vector<double> elevations(grid->totalCellCount, 180.0);
    for (std::size_t index = 0U; index < grid->totalCellCount; ++index) {
        elevations[index] = 120.0 + 950.0 * grid->cellDirections[index].coordinateX;
    }
    auto planetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(grid, planetRadiusMeters, elevations, {}, {}, true));
    const SurfaceRelief relief{.planetaryCells = planetary, .baseRevision = 1U, .revision = 1U};
    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    static_cast<void>(alignTerrainChart(explorer, planetRadiusMeters));

    const PlanetaryMesoTileKey westKey{.tileEastIndex = 0, .tileSouthIndex = 0, .planetSeed = 42U};
    const PlanetaryMesoTileKey eastKey{.tileEastIndex = 1, .tileSouthIndex = 0, .planetSeed = 42U};
    core::WorkQueue workQueue(4U);
    const PlanetaryMesoSeedGrid westSerial =
        samplePlanetaryMesoSeedGrid(westKey, explorer, relief, planetRadiusMeters, nullptr, nullptr);
    const PlanetaryMesoSeedGrid westParallel =
        samplePlanetaryMesoSeedGrid(westKey, explorer, relief, planetRadiusMeters, nullptr, &workQueue);
    const PlanetaryMesoSeedGrid eastParallel =
        samplePlanetaryMesoSeedGrid(eastKey, explorer, relief, planetRadiusMeters, nullptr, &workQueue);

    const bool parallelBitwiseOk = (westSerial.operatorWeightsARgba8 == westParallel.operatorWeightsARgba8) &&
                                   (westSerial.operatorWeightsBRgba8 == westParallel.operatorWeightsBRgba8) &&
                                   (westSerial.operatorWeightsCRgba8 == westParallel.operatorWeightsCRgba8);
    std::uint32_t haloMismatches = 0U;
    constexpr std::uint32_t overlapColumns = liveMesoSeedGridDimension - liveMesoSeedGridInnerStrideCells;
    for (std::uint32_t row = 0U; row < liveMesoSeedGridDimension; ++row) {
        for (std::uint32_t overlap = 1U; overlap + 1U < overlapColumns; ++overlap) {
            const std::size_t westIndex = static_cast<std::size_t>(row) * liveMesoSeedGridDimension +
                                          (overlap + liveMesoSeedGridInnerStrideCells);
            const std::size_t eastIndex = static_cast<std::size_t>(row) * liveMesoSeedGridDimension + overlap;
            if (westParallel.operatorWeightsARgba8[westIndex] != eastParallel.operatorWeightsARgba8[eastIndex] ||
                westParallel.operatorWeightsBRgba8[westIndex] != eastParallel.operatorWeightsBRgba8[eastIndex] ||
                westParallel.operatorWeightsCRgba8[westIndex] != eastParallel.operatorWeightsCRgba8[eastIndex]) {
                ++haloMismatches;
            }
        }
    }
    if (!parallelBitwiseOk || haloMismatches != 0U) {
        std::fprintf(stderr, "[FAIL] OperatorWeightHaloParity: 1T==NT=%d haloMismatches=%u\n",
                     parallelBitwiseOk ? 1 : 0, haloMismatches);
        return false;
    }
    return true;
}

} // namespace derivean::terrain::test::detail
