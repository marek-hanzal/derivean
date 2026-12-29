#pragma once

#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "vector/fn/SphericalGeometry.hpp"

#include <algorithm>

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

    // Verify real 3D stepped polygonal dark charcoal basalt slabs (+0.95 m+) over recessed blazing molten rifts
    // (-0.45 m), per-slab age-scaled temperatures (620..920 K at 1650 K bulk), fiery incandescent rifts (>= 1420 K),
    // and continuous cooling rift closure.
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(moltenContext.unitDirection, eastTangent, northTangent);
    double minimumSlabReliefMeters = 1.0e9;
    double maximumSlabReliefMeters = -1.0e9;
    float minimumSlabTemperatureKelvin = 1.0e9f;
    float maximumSlabTemperatureKelvin = 0.0f;
    bool sawCoolDarkSlabTop = false;
    bool sawHotRecessedRift = false;
    for (int offsetEast = -24; offsetEast <= 24; offsetEast += 2) {
        for (int offsetNorth = -24; offsetNorth <= 24; offsetNorth += 2) {
            const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
                moltenContext.unitDirection,
                core::addVectors(core::scaleVector(eastTangent, static_cast<double>(offsetEast) / moltenContext.planetRadiusMeters),
                                 core::scaleVector(northTangent, static_cast<double>(offsetNorth) / moltenContext.planetRadiusMeters))));
            const core::Vector3Double queryPoint = core::scaleVector(
                shiftedDirection, moltenContext.planetRadiusMeters + moltenContext.elevationMeters);
            const ArchetypeCompositeSample sample = evaluateArchetypeHierarchy(
                queryPoint, moltenContext, LiveArchetypeEvents{}, ArchetypeDetailBudget{.detailBudget = 1.0});
            const double reliefMeters = -sample.volume.signedDistanceMeters;
            minimumSlabReliefMeters = std::min(minimumSlabReliefMeters, reliefMeters);
            maximumSlabReliefMeters = std::max(maximumSlabReliefMeters, reliefMeters);
            minimumSlabTemperatureKelvin = std::min(minimumSlabTemperatureKelvin, sample.volume.temperatureKelvin);
            maximumSlabTemperatureKelvin = std::max(maximumSlabTemperatureKelvin, sample.volume.temperatureKelvin);
            if (reliefMeters > 0.70 && sample.volume.temperatureKelvin >= 610.0f &&
                sample.volume.temperatureKelvin <= 930.0f && sample.volume.linearAlbedoRgb.r >= 0.045f &&
                sample.volume.linearAlbedoRgb.r <= 0.105f && sample.volume.roughness >= 0.64f) {
                sawCoolDarkSlabTop = true;
            }
            if (reliefMeters < -0.25 && sample.volume.temperatureKelvin >= 1'420.0f &&
                sample.volume.roughness <= 0.45f) {
                sawHotRecessedRift = true;
            }
        }
    }
    WorldArchetypeContext coolingCrustContext = moltenContext;
    coolingCrustContext.surfaceLiquidFraction = 0.0;
    float maximumCooledTemperatureKelvin = 0.0f;
    for (int offsetEast = -16; offsetEast <= 16; offsetEast += 4) {
        const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
            coolingCrustContext.unitDirection,
            core::scaleVector(eastTangent, static_cast<double>(offsetEast) / coolingCrustContext.planetRadiusMeters)));
        const core::Vector3Double queryPoint = core::scaleVector(
            shiftedDirection, coolingCrustContext.planetRadiusMeters + coolingCrustContext.elevationMeters);
        const ArchetypeCompositeSample cooledSample = evaluateArchetypeHierarchy(
            queryPoint, coolingCrustContext, LiveArchetypeEvents{}, ArchetypeDetailBudget{.detailBudget = 1.0});
        maximumCooledTemperatureKelvin = std::max(maximumCooledTemperatureKelvin, cooledSample.volume.temperatureKelvin);
    }

    const bool moltenValid =
        moltenFullBudget.regionalWeights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean &&
        !moltenFullBudget.regionalWeights.isFallback && !moltenFullBudget.volume.isFallbackGrey &&
        moltenFullBudget.fluid.hasFluid && moltenFullBudget.fluid.fluidMeltFraction > 0.70f &&
        moltenFullBudget.fluid.coolingCrustSkinFraction > 0.40f && moltenZeroBudget.instances.empty() &&
        !moltenHalfBudget.instances.empty() && moltenFullBudget.instances.size() >= moltenHalfBudget.instances.size() &&
        moltenFullBudget.instances.size() <= maximumInstancesPerArchetypeSample && !solidifiedSample.fluid.hasFluid &&
        solidifiedSample.regionalWeights.primaryIdentifier == ArchetypeIdentifier::Fallback && sawCoolDarkSlabTop &&
        sawHotRecessedRift && (maximumSlabReliefMeters - minimumSlabReliefMeters) >= 1.25 &&
        minimumSlabTemperatureKelvin <= 760.0f && maximumSlabTemperatureKelvin >= 1'420.0f &&
        maximumCooledTemperatureKelvin <= 930.0f;
    if (!moltenValid) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: MoltenSilicateOcean or DetailBudget check failed "
                     "(relief=[%.2f, %.2f] m, temp=[%.1f, %.1f] K, cooledMax=%.1f K, darkTop=%d, hotRift=%d)\n",
                     minimumSlabReliefMeters, maximumSlabReliefMeters, minimumSlabTemperatureKelvin,
                     maximumSlabTemperatureKelvin, maximumCooledTemperatureKelvin, sawCoolDarkSlabTop ? 1 : 0,
                     sawHotRecessedRift ? 1 : 0);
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
