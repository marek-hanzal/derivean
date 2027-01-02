#pragma once

#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalLocalFeatureChannels.hpp"

#include <cmath>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyMoltenOceanWaterOceanBudgetAndToggles() {
    using namespace terrainArchetypes;

    // 1. MoltenSilicateOcean classification + FluidChannel + solidification transition to Fallback.
    WorldArchetypeContext moltenContext{};
    moltenContext.unitDirection = core::normalizeVector(core::Vector3Double{0.6, 0.8, 0.0});
    moltenContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    moltenContext.elevationMeters = 100.0;
    moltenContext.worldPositionMeters = makeRadialQueryPosition(moltenContext, 0.0);
    moltenContext.surfaceTemperatureKelvin = 1'650.0;
    moltenContext.surfaceLiquidFraction = 0.72;
    moltenContext.crustalTotalThicknessMeters = 2'000.0;
    moltenContext.planetSeed = 1337U;
    moltenContext.columnIndex = 12U;

    const core::Vector3Double moltenSurfaceQuery = makeRadialQueryPosition(moltenContext, 0.0);
    const RegionalArchetypeWeights moltenWeights = evaluateRegionalArchetype(moltenContext);
    const LocalFeatureArchetypeResult moltenFullBudget = terrainArchetypes::detail::evaluateMoltenSilicateArchetype(
        moltenSurfaceQuery, moltenContext.elevationMeters, moltenContext, 0.25);

    WorldArchetypeContext solidifiedContext = moltenContext;
    solidifiedContext.surfaceTemperatureKelvin = 320.0;
    solidifiedContext.surfaceLiquidFraction = 0.0;
    const RegionalArchetypeWeights solidifiedWeights = evaluateRegionalArchetype(solidifiedContext);
    const LocalFeatureArchetypeResult solidifiedSample = terrainArchetypes::detail::evaluateMoltenSilicateArchetype(
        moltenSurfaceQuery, solidifiedContext.elevationMeters, solidifiedContext, 0.25);

    const bool moltenValid = moltenWeights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean &&
                             !moltenWeights.isFallback && !moltenFullBudget.volume.isFallbackGrey &&
                             moltenFullBudget.fluid.hasFluid && moltenFullBudget.fluid.fluidMeltFraction > 0.70f &&
                             std::abs(moltenFullBudget.volume.signedDistanceMeters) < 1.0e-6 &&
                             moltenFullBudget.volume.temperatureKelvin >= 1'600.0f &&
                             !solidifiedSample.fluid.hasFluid &&
                             solidifiedWeights.primaryIdentifier == ArchetypeIdentifier::Fallback;
    if (!moltenValid) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: MoltenSilicateOcean classification/solidification failed "
                     "(melt=%.2f T=%.1f K)\n",
                     moltenFullBudget.fluid.fluidMeltFraction, moltenFullBudget.volume.temperatureKelvin);
        return false;
    }

    // 2. LiquidWaterOcean regional classification + seabed micro-relief bounds.
    WorldArchetypeContext waterContext{};
    waterContext.unitDirection = core::normalizeVector(core::Vector3Double{-0.3, 0.4, 0.866});
    waterContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    waterContext.elevationMeters = -18.0;
    waterContext.worldPositionMeters = makeRadialQueryPosition(waterContext, 0.0);
    waterContext.surfaceTemperatureKelvin = 270.0;
    waterContext.waterDepthMeters = 18.0;
    waterContext.surfaceIceFraction = 0.65;
    waterContext.carbonateFraction = 0.80;
    waterContext.biogenicCarbonateFraction = 0.70;
    waterContext.planetSeed = 1337U;
    waterContext.columnIndex = 44U;

    const RegionalArchetypeWeights waterWeights = evaluateRegionalArchetype(waterContext);
    const ArchetypeLandCornerElevationSample waterSeabed =
        evaluateArchetypeLandCornerElevationSample(waterContext.unitDirection, waterContext, waterWeights, 1.0, 0.25);
    const bool waterValid = waterWeights.primaryIdentifier == ArchetypeIdentifier::LiquidWaterOcean &&
                            !waterWeights.isFallback && waterSeabed.valid &&
                            std::abs(waterSeabed.solidBedElevationMeters - waterContext.elevationMeters) <=
                                seabedMicroReliefAmplitudeMeters + 1.0e-6;
    if (!waterValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: LiquidWaterOcean + sea ice check failed\n");
        return false;
    }

    // 3. Live debug toggles: forceFallbackMode and per-archetype bitmask disables.
    ArchetypeDebugSettings forceFallback{};
    forceFallback.forceFallbackMode = true;
    const RegionalArchetypeWeights forcedFallbackWeights = evaluateRegionalArchetype(moltenContext, forceFallback);

    ArchetypeDebugSettings maskOutMolten{};
    maskOutMolten.enabledArchetypeBitmask =
        allArchetypesEnabledBitmask & ~archetypeIdentifierBitmaskBit(ArchetypeIdentifier::MoltenSilicateOcean);
    const RegionalArchetypeWeights maskedWeights = evaluateRegionalArchetype(moltenContext, maskOutMolten);

    const bool togglesValid =
        forcedFallbackWeights.isFallback && forcedFallbackWeights.primaryIdentifier == ArchetypeIdentifier::Fallback &&
        maskedWeights.primaryIdentifier == ArchetypeIdentifier::Fallback && maskedWeights.isFallback;
    if (!togglesValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: debug toggle overrides failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
