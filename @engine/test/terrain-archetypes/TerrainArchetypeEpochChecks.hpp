#pragma once

#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/InternalMoltenCrustSlabField.hpp"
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
    const ArchetypeCompositeSample moltenFullBudget =
        evaluateArchetypeHierarchy(moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{},
                                   ArchetypeLodContext{.lodLevel = 0U,
                                                       .tileEdgeMeters = 16.0,
                                                       .distanceToObserverMeters = 20.0,
                                                       .horizontalFilterWidthMeters = 0.25,
                                                       .metersPerPixel = 0.04});
    const ArchetypeCompositeSample moltenHalfBudget =
        evaluateArchetypeHierarchy(moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{},
                                   ArchetypeLodContext{.lodLevel = 1U,
                                                       .tileEdgeMeters = 32.0,
                                                       .distanceToObserverMeters = 130.0,
                                                       .horizontalFilterWidthMeters = 0.50,
                                                       .metersPerPixel = 0.07});
    const ArchetypeCompositeSample moltenZeroBudget =
        evaluateArchetypeHierarchy(moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{},
                                   ArchetypeLodContext{.lodLevel = 3U,
                                                       .tileEdgeMeters = 128.0,
                                                       .distanceToObserverMeters = 600.0,
                                                       .horizontalFilterWidthMeters = 2.0,
                                                       .metersPerPixel = 0.80});

    WorldArchetypeContext solidifiedContext = moltenContext;
    solidifiedContext.surfaceTemperatureKelvin = 320.0;
    solidifiedContext.surfaceLiquidFraction = 0.0;
    const ArchetypeCompositeSample solidifiedSample = evaluateArchetypeHierarchy(moltenSurfaceQuery, solidifiedContext);

    // Verify real 3D stepped interlocking polygonal crust slabs (+1.10 m tops, ~75-82% coverage) over recessed blazing
    // molten rifts (-0.50 m), per-slab age-scaled temperatures across old/mid/young plates strictly cooler than bulk
    // rifts, proportional scaling at 2,398 K, and continuous cooling rift closure as liquidFraction -> 0.
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(moltenContext.unitDirection, eastTangent, northTangent);
    double minimumSlabReliefMeters = 1.0e9;
    double maximumSlabReliefMeters = -1.0e9;
    float minimumSlabTopTemperatureKelvin = 1.0e9f;
    float maximumSlabTopTemperatureKelvin = 0.0f;
    float minimumHotRiftTemperatureKelvin = 1.0e9f;
    float maximumSlabTemperatureKelvin = 0.0f;
    int solidSlabSampleCount = 0;
    int totalGridSampleCount = 0;
    bool sawCoolDarkSlabTop = false;
    bool sawHotRecessedRift = false;
    for (int offsetEast = -42; offsetEast <= 42; offsetEast += 2) {
        for (int offsetNorth = -42; offsetNorth <= 42; offsetNorth += 2) {
            const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
                moltenContext.unitDirection,
                core::addVectors(
                    core::scaleVector(eastTangent, static_cast<double>(offsetEast) / moltenContext.planetRadiusMeters),
                    core::scaleVector(northTangent,
                                      static_cast<double>(offsetNorth) / moltenContext.planetRadiusMeters))));
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, moltenContext.planetRadiusMeters + moltenContext.elevationMeters);
            const ArchetypeCompositeSample sample =
                evaluateArchetypeHierarchy(queryPoint, moltenContext, LiveArchetypeEvents{}, ArchetypeLodContext{});
            const double reliefMeters = -sample.volume.signedDistanceMeters;
            minimumSlabReliefMeters = std::min(minimumSlabReliefMeters, reliefMeters);
            maximumSlabReliefMeters = std::max(maximumSlabReliefMeters, reliefMeters);
            maximumSlabTemperatureKelvin = std::max(maximumSlabTemperatureKelvin, sample.volume.temperatureKelvin);
            ++totalGridSampleCount;
            if (sample.volume.moltenCrustWeight >= 0.5f) {
                ++solidSlabSampleCount;
            }
            if (reliefMeters > 0.75 && sample.volume.moltenCrustWeight >= 0.98f) {
                minimumSlabTopTemperatureKelvin =
                    std::min(minimumSlabTopTemperatureKelvin, sample.volume.temperatureKelvin);
                maximumSlabTopTemperatureKelvin =
                    std::max(maximumSlabTopTemperatureKelvin, sample.volume.temperatureKelvin);
                if (sample.volume.temperatureKelvin >= 760.0f && sample.volume.temperatureKelvin <= 1'165.0f &&
                    sample.volume.linearAlbedoRgb.r >= 0.050f && sample.volume.linearAlbedoRgb.r <= 0.130f &&
                    sample.volume.roughness >= 0.42f && sample.volume.roughness <= 0.87f) {
                    sawCoolDarkSlabTop = true;
                }
            }
            if (reliefMeters < -0.30 && sample.volume.temperatureKelvin >= 1'480.0f &&
                sample.volume.roughness <= 0.45f) {
                minimumHotRiftTemperatureKelvin =
                    std::min(minimumHotRiftTemperatureKelvin, sample.volume.temperatureKelvin);
                sawHotRecessedRift = true;
            }
        }
    }
    const double solidPlateCoverageFraction =
        static_cast<double>(solidSlabSampleCount) / static_cast<double>(std::max(totalGridSampleCount, 1));
    const double oldSlabAtHighBulkKelvin = terrainArchetypes::detail::evaluatePerSlabTopTemperatureKelvin(1.0, 2'398.0);
    const double midSlabAtHighBulkKelvin = terrainArchetypes::detail::evaluatePerSlabTopTemperatureKelvin(0.5, 2'398.0);
    const double youngSlabAtHighBulkKelvin =
        terrainArchetypes::detail::evaluatePerSlabTopTemperatureKelvin(0.0, 2'398.0);
    const bool highBulkThermalSpreadValid =
        oldSlabAtHighBulkKelvin >= 1'180.0 && oldSlabAtHighBulkKelvin <= 1'220.0 &&
        midSlabAtHighBulkKelvin >= 1'420.0 && midSlabAtHighBulkKelvin <= 1'460.0 &&
        youngSlabAtHighBulkKelvin >= 1'660.0 && youngSlabAtHighBulkKelvin <= 1'700.0 &&
        oldSlabAtHighBulkKelvin < midSlabAtHighBulkKelvin && midSlabAtHighBulkKelvin < youngSlabAtHighBulkKelvin &&
        youngSlabAtHighBulkKelvin < 2'398.0;

    WorldArchetypeContext coolingCrustContext = moltenContext;
    coolingCrustContext.surfaceLiquidFraction = 0.0;
    float maximumCooledTemperatureKelvin = 0.0f;
    for (int offsetEast = -24; offsetEast <= 24; offsetEast += 4) {
        const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
            coolingCrustContext.unitDirection,
            core::scaleVector(eastTangent, static_cast<double>(offsetEast) / coolingCrustContext.planetRadiusMeters)));
        const core::Vector3Double queryPoint = core::scaleVector(
            shiftedDirection, coolingCrustContext.planetRadiusMeters + coolingCrustContext.elevationMeters);
        const ArchetypeCompositeSample cooledSample =
            evaluateArchetypeHierarchy(queryPoint, coolingCrustContext, LiveArchetypeEvents{}, ArchetypeLodContext{});
        maximumCooledTemperatureKelvin =
            std::max(maximumCooledTemperatureKelvin, cooledSample.volume.temperatureKelvin);
    }

    const bool moltenValid =
        moltenFullBudget.regionalWeights.primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean &&
        !moltenFullBudget.regionalWeights.isFallback && !moltenFullBudget.volume.isFallbackGrey &&
        moltenFullBudget.fluid.hasFluid && moltenFullBudget.fluid.fluidMeltFraction > 0.70f &&
        moltenFullBudget.fluid.coolingCrustSkinFraction > 0.40f && moltenZeroBudget.instances.empty() &&
        !moltenHalfBudget.instances.empty() && moltenFullBudget.instances.size() >= moltenHalfBudget.instances.size() &&
        moltenFullBudget.instances.size() <= maximumInstancesPerArchetypeSample && !solidifiedSample.fluid.hasFluid &&
        solidifiedSample.regionalWeights.primaryIdentifier == ArchetypeIdentifier::Fallback && sawCoolDarkSlabTop &&
        sawHotRecessedRift && (maximumSlabReliefMeters - minimumSlabReliefMeters) >= 1.40 &&
        solidPlateCoverageFraction >= 0.65 && solidPlateCoverageFraction <= 0.88 &&
        (maximumSlabTopTemperatureKelvin - minimumSlabTopTemperatureKelvin) >= 140.0f &&
        maximumSlabTopTemperatureKelvin < minimumHotRiftTemperatureKelvin && maximumSlabTemperatureKelvin >= 1'510.0f &&
        maximumCooledTemperatureKelvin <= 1'165.0f && highBulkThermalSpreadValid;
    if (!moltenValid) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: MoltenSilicateOcean or DetailBudget check failed "
                     "(relief=[%.2f, %.2f] m, coverage=%.2f, slabTop=[%.1f, %.1f] K, riftMin=%.1f K, max=%.1f K, "
                     "cooledMax=%.1f K, highBulk=[%.1f, %.1f, %.1f] K, darkTop=%d, hotRift=%d)\n",
                     minimumSlabReliefMeters, maximumSlabReliefMeters, solidPlateCoverageFraction,
                     minimumSlabTopTemperatureKelvin, maximumSlabTopTemperatureKelvin, minimumHotRiftTemperatureKelvin,
                     maximumSlabTemperatureKelvin, maximumCooledTemperatureKelvin, oldSlabAtHighBulkKelvin,
                     midSlabAtHighBulkKelvin, youngSlabAtHighBulkKelvin, sawCoolDarkSlabTop ? 1 : 0,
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
        moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{}, ArchetypeLodContext{}, forceFallback);

    ArchetypeDebugSettings disableFluidAndInstances{};
    disableFluidAndInstances.enableFluidChannel = false;
    disableFluidAndInstances.enableInstanceChannel = false;
    const ArchetypeCompositeSample channelMutedSample = evaluateArchetypeHierarchy(
        moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{}, ArchetypeLodContext{}, disableFluidAndInstances);

    ArchetypeDebugSettings maskOutMolten{};
    maskOutMolten.enabledArchetypeBitmask =
        allArchetypesEnabledBitmask & ~archetypeIdentifierBitmaskBit(ArchetypeIdentifier::MoltenSilicateOcean);
    const ArchetypeCompositeSample maskedSample = evaluateArchetypeHierarchy(
        moltenSurfaceQuery, moltenContext, LiveArchetypeEvents{}, ArchetypeLodContext{}, maskOutMolten);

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
