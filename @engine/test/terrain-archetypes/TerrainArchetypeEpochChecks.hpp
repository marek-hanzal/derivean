#pragma once

#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyMoltenOceanWaterOceanBudgetAndToggles() {
    using namespace terrainArchetypes;

    // 1. MoltenSilicateOcean: FluidChannel + VolumeChannel chilled crust + seamless cooling solidification.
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
    const ArchetypeCompositeSample moltenFullBudget = evaluateArchetypeHierarchy(
        moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{}, ArchetypeDetailBudget{.detailBudget = 1.0});
    const ArchetypeCompositeSample moltenHalfBudget = evaluateArchetypeHierarchy(
        moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{}, ArchetypeDetailBudget{.detailBudget = 0.5});
    const ArchetypeCompositeSample moltenZeroBudget = evaluateArchetypeHierarchy(
        moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{}, ArchetypeDetailBudget{.detailBudget = 0.0});

    WorldArchetypeContext solidifiedContext = moltenContext;
    solidifiedContext.surfaceTemperatureKelvin = 320.0;
    solidifiedContext.surfaceLiquidFraction = 0.0;
    const ArchetypeCompositeSample solidifiedSample = evaluateArchetypeHierarchy(moltenSurfaceQuery, solidifiedContext);

    const bool moltenValid =
        moltenFullBudget.regionalWeights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean &&
        !moltenFullBudget.regionalWeights.isFallback && !moltenFullBudget.volume.isFallbackGrey &&
        moltenFullBudget.fluid.hasFluid && moltenFullBudget.fluid.fluidMeltFraction > 0.70f &&
        moltenFullBudget.fluid.coolingCrustSkinFraction > 0.40f && moltenZeroBudget.instances.empty() &&
        !moltenHalfBudget.instances.empty() && moltenFullBudget.instances.size() >= moltenHalfBudget.instances.size() &&
        moltenFullBudget.instances.size() <= maximumInstancesPerArchetypeSample && !solidifiedSample.fluid.hasFluid &&
        solidifiedSample.regionalWeights.primaryIdentifier == ArchetypeIdentifier::Fallback;
    if (!moltenValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: MoltenSilicateOcean or DetailBudget check failed\n");
        return false;
    }

    // 2. LiquidWaterOcean + sea ice + biogenic carbonate seabed optics.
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

    const ArchetypeCompositeSample waterSample =
        evaluateArchetypeHierarchy(makeRadialQueryPosition(waterContext, 0.0), waterContext);
    const bool waterValid = waterSample.regionalWeights.primaryIdentifier == ArchetypeIdentifier::LiquidWaterOcean &&
                            !waterSample.regionalWeights.isFallback && waterSample.fluid.hasFluid &&
                            std::abs(waterSample.fluid.fluidSurfaceElevationMeters - 0.0) < 1.0e-6 &&
                            std::abs(waterSample.fluid.fluidDepthMeters - 18.0) < 1.0e-6 &&
                            std::abs(waterSample.fluid.surfaceIceCoverFraction - 0.65f) < 1.0e-5f &&
                            waterSample.fluid.fluidMeltFraction == 0.0f &&
                            waterSample.fluid.opticalAbsorptionRgb == pureLiquidWaterOpticalAbsorptionRgb &&
                            std::abs(waterSample.volume.biogenicCarbonateFraction - 0.70f) < 1.0e-5f &&
                            !waterSample.instances.empty() &&
                            waterSample.instances.front().categoryCode == microClutterCategoryCarbonateRubble;
    if (!waterValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: LiquidWaterOcean + sea ice check failed\n");
        return false;
    }

    // 3. Live debug toggles: forceFallbackMode, channel disables, and per-archetype bitmask disables.
    ArchetypeDebugSettings forceFallback{};
    forceFallback.forceFallbackMode = true;
    const ArchetypeCompositeSample forcedFallbackSample = evaluateArchetypeHierarchy(
        moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{}, ArchetypeDetailBudget{}, forceFallback);

    ArchetypeDebugSettings disableFluidAndInstances{};
    disableFluidAndInstances.enableFluidChannel = false;
    disableFluidAndInstances.enableInstanceChannel = false;
    const ArchetypeCompositeSample channelMutedSample = evaluateArchetypeHierarchy(
        moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{}, ArchetypeDetailBudget{}, disableFluidAndInstances);

    ArchetypeDebugSettings maskOutMolten{};
    maskOutMolten.enabledArchetypeBitmask =
        allArchetypesEnabledBitmask & ~archetypeIdentifierBitmaskBit(ArchetypeIdentifier::MoltenSilicateOcean);
    const ArchetypeCompositeSample maskedSample = evaluateArchetypeHierarchy(
        moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{}, ArchetypeDetailBudget{}, maskOutMolten);

    const bool togglesValid =
        forcedFallbackSample.regionalWeights.isFallback && forcedFallbackSample.volume.isFallbackGrey &&
        forcedFallbackSample.volume.linearAlbedoRgb == fallbackLinearAlbedoRgb &&
        !forcedFallbackSample.fluid.hasFluid && forcedFallbackSample.instances.empty() &&
        channelMutedSample.regionalWeights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean &&
        !channelMutedSample.fluid.hasFluid && channelMutedSample.instances.empty() &&
        maskedSample.regionalWeights.primaryIdentifier == ArchetypeIdentifier::Fallback && !maskedSample.fluid.hasFluid;
    if (!togglesValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: debug toggle overrides failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
