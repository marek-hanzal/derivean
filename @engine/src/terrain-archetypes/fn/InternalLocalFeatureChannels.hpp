#pragma once

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactChannel.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeMatter.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereMatter.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorChannel.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteMatter.hpp"
#include "terrain-archetypes/fn/InternalMoltenCrustSlabField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicSurfaceMatter.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionFluid.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionMatter.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline ArchetypeVolumeSample buildRawFallbackVolumeSample(
    double queryElevationMeters, const WorldArchetypeContext& worldContext) noexcept {
    const double surfaceElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    return ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - surfaceElevationMeters,
        .linearAlbedoRgb = fallbackLinearAlbedoRgb,
        .roughness = fallbackSurfaceRoughness,
        .temperatureKelvin = static_cast<float>(temperatureKelvin),
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = 0.0f,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .isFallbackGrey = true,
    };
}

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateMoltenSilicateArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double horizontalFilterWidthMeters = 0.25) noexcept {
    const double surfaceElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, silicateSolidusTemperatureKelvin);
    const double liquidFraction = sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);
    const double effectiveSlabDetailBudget = std::clamp(
        1.0 - evaluateHermiteSmoothStep(moltenCrustReliefFilterFadeStartMeters, moltenCrustReliefFilterFadeEndMeters,
                                        sanitizeNonNegativeDouble(horizontalFilterWidthMeters)),
        0.0, 1.0);

    const MoltenCrustSlabFieldSample slabSample = evaluateMoltenCrustSlabFieldSample(
        queryPositionMeters, worldContext.planetRadiusMeters, worldContext.planetSeed, temperatureKelvin,
        liquidFraction, effectiveSlabDetailBudget);

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - (surfaceElevationMeters + slabSample.reliefMeters),
        .linearAlbedoRgb = slabSample.linearAlbedoRgb,
        .roughness = slabSample.roughness,
        .temperatureKelvin = static_cast<float>(slabSample.surfaceTemperatureKelvin),
        .moltenCrustWeight = static_cast<float>(slabSample.solidCrustMask),
        .wetnessFraction = 0.0f,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction = 0.0f,
        .isFallbackGrey = false,
    };

    if (liquidFraction > moltenSilicateMinimumLiquidFraction || temperatureKelvin >= silicateSolidusTemperatureKelvin) {
        const double referenceCrustDepthMeters =
            std::clamp(sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters),
                       moltenMinimumCrustReferenceMeters, moltenMaximumFluidDepthReferenceMeters);
        const double effectiveMeltFraction =
            std::max(liquidFraction, evaluateHermiteSmoothStep(silicateSolidusTemperatureKelvin,
                                                               silicateLiquidusTemperatureKelvin, temperatureKelvin));
        result.fluid = ArchetypeFluidSample{
            .hasFluid = true,
            .fluidSurfaceElevationMeters = surfaceElevationMeters,
            .fluidDepthMeters =
                std::max(moltenMinimumFluidDepthMeters, effectiveMeltFraction * referenceCrustDepthMeters),
            .fluidTemperatureKelvin = static_cast<float>(temperatureKelvin),
            .fluidMeltFraction = static_cast<float>(std::clamp(effectiveMeltFraction, 0.0, 1.0)),
            .coolingCrustSkinFraction = static_cast<float>(slabSample.coolingCrustSkinFraction),
            .surfaceIceCoverFraction = 0.0f,
            .flowVelocityMetersPerSecond =
                static_cast<float>(sanitizeNonNegativeDouble(worldContext.liveFlowVelocityMetersPerSecond)),
            .opticalAbsorptionRgb = moltenSilicateOpticalAbsorptionRgb,
            .isFallback = false,
        };
    }
    return result;
}

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateLiquidWaterOceanArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double horizontalFilterWidthMeters = 0.25) noexcept {
    const double seabedElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double waterDepthMeters = sanitizeNonNegativeDouble(worldContext.waterDepthMeters);
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double seaIceCoverFraction = sanitizeClampedUnitDouble(worldContext.surfaceIceFraction);
    const double effectiveSeabedDetailBudget = std::clamp(
        1.0 - evaluateHermiteSmoothStep(1.25, 6.0, sanitizeNonNegativeDouble(horizontalFilterWidthMeters)), 0.0, 1.0);

    const double shallowReliefFade =
        1.0 - evaluateHermiteSmoothStep(5.0, seabedMicroReliefFadeDepthMeters, waterDepthMeters);
    const double seabedNoise = evaluateSmoothLatticeNoiseSigned(queryPositionMeters, seabedMicroReliefScaleMeters,
                                                                worldContext.planetSeed ^ 0x53454142454431ULL);
    const double seabedReliefMeters =
        seabedMicroReliefAmplitudeMeters * seabedNoise * shallowReliefFade * effectiveSeabedDetailBudget;

    const glm::vec3 drySeabedAlbedoRgb =
        evaluateDataDrivenLithologyAlbedoRgb(worldContext.basaltFraction, worldContext.felsicFraction,
                                             worldContext.carbonateFraction, worldContext.biogenicCarbonateFraction);
    const glm::vec3 submergedSeabedAlbedoRgb =
        surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(drySeabedAlbedoRgb, 1.0);

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - (seabedElevationMeters + seabedReliefMeters),
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(submergedSeabedAlbedoRgb),
        .roughness = submergedSeabedRoughness,
        .temperatureKelvin = static_cast<float>(temperatureKelvin),
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = 1.0f,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .isFallbackGrey = false,
    };

    if (waterDepthMeters >= liquidWaterMinimumDepthMeters) {
        result.fluid = ArchetypeFluidSample{
            .hasFluid = true,
            .fluidSurfaceElevationMeters = seabedElevationMeters + waterDepthMeters,
            .fluidDepthMeters = waterDepthMeters,
            .fluidTemperatureKelvin = static_cast<float>(temperatureKelvin),
            .fluidMeltFraction = 0.0f,
            .coolingCrustSkinFraction = 0.0f,
            .surfaceIceCoverFraction = static_cast<float>(seaIceCoverFraction),
            .flowVelocityMetersPerSecond =
                static_cast<float>(sanitizeNonNegativeDouble(worldContext.liveFlowVelocityMetersPerSecond)),
            .opticalAbsorptionRgb = pureLiquidWaterOpticalAbsorptionRgb,
            .isFallback = false,
        };
    }
    return result;
}

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateOrogenicFoldBeltArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double threeDimensionalGate,
    double horizontalFilterWidthMeters = 0.25) noexcept {
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const OrogenicMacroEvaluationSample macroSample =
        evaluateOrogenicFoldBeltMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
    const double sculptedElevationMeters = baseElevationMeters + macroSample.reliefMeters;
    const OrogenicGeomorphologyFactors geomorphology{
        .talusApronWeight = macroSample.talusApronWeight,
        .cirqueBowlWeight = macroSample.cirqueBowlWeight,
        .foliationPhase = macroSample.foliationPhase,
        .couloirConcavity = macroSample.couloirConcavity,
        .buttressExposure = macroSample.buttressExposure,
        .structuralBenchMask = macroSample.structuralBenchMask,
    };
    const OrogenicSurfaceMatterResult surfaceMatter = evaluateOrogenicSurfaceMatter(
        queryPositionMeters, sculptedElevationMeters, macroSample.macroUpwardNormalCosine, geomorphology, worldContext);
    const double threeDimensionalNyquist =
        1.0 - evaluateHermiteSmoothStep(1.2, 5.5, sanitizeNonNegativeDouble(horizontalFilterWidthMeters));
    const double cliffAmplitudeGate =
        evaluateHermiteSmoothStep(baseElevationMeters - 56.0, baseElevationMeters + 220.0, sculptedElevationMeters);

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - sculptedElevationMeters,
        .linearAlbedoRgb = surfaceMatter.linearAlbedoRgb,
        .roughness = surfaceMatter.roughness,
        .temperatureKelvin = surfaceMatter.temperatureKelvin,
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = 0.0f,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .primaryMatterClass = surfaceMatter.primaryMatterClass,
        .secondaryMatterClass = surfaceMatter.secondaryMatterClass,
        .secondaryMatterBlend = surfaceMatter.secondaryMatterBlend,
        .stratigraphicBandPhase = surfaceMatter.stratigraphicBandPhase,
        .snowIceCoverFraction = surfaceMatter.snowIceCoverFraction,
        .bareBedrockExposure = surfaceMatter.bareBedrockExposure,
        .threeDimensionalDetailAmplitudeMeters =
            static_cast<float>(3.6 * threeDimensionalNyquist * cliffAmplitudeGate * threeDimensionalGate),
        .isFallbackGrey = false,
    };
    return result;
}

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateStratifiedFluvialIncisionArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double threeDimensionalGate,
    double horizontalFilterWidthMeters = 0.25) noexcept {
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const StratifiedIncisionMacroSample macroSample =
        evaluateStratifiedIncisionMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
    const double sculptedElevationMeters = baseElevationMeters + macroSample.reliefMeters;
    const StratifiedIncisionMatterResult surfaceMatter = evaluateStratifiedIncisionSurfaceMatter(
        queryPositionMeters, sculptedElevationMeters, macroSample.macroUpwardNormalCosine,
        macroSample.caprockElevationOffsetMeters, macroSample.trunkNormalizedCoordinate, worldContext,
        macroSample.talusFanWeight, macroSample.verticalFluteMask);
    const double threeDimensionalNyquist =
        evaluateWavelengthNyquistWeight(14.0, sanitizeNonNegativeDouble(horizontalFilterWidthMeters));
    const double canyonDepthMeters = std::max(0.0, macroSample.caprockElevationOffsetMeters - macroSample.reliefMeters);
    const double cliffWallGate = evaluateHermiteSmoothStep(8.0, 22.0, canyonDepthMeters) *
                                 (1.0 - evaluateHermiteSmoothStep(530.0, 560.0, canyonDepthMeters));

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - sculptedElevationMeters,
        .linearAlbedoRgb = surfaceMatter.linearAlbedoRgb,
        .roughness = surfaceMatter.roughness,
        .temperatureKelvin = surfaceMatter.temperatureKelvin,
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = surfaceMatter.wetnessFraction,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .primaryMatterClass = surfaceMatter.primaryMatterClass,
        .secondaryMatterClass = surfaceMatter.secondaryMatterClass,
        .secondaryMatterBlend = surfaceMatter.secondaryMatterBlend,
        .stratigraphicBandPhase = surfaceMatter.stratigraphicBandPhase,
        .snowIceCoverFraction = 0.0f,
        .bareBedrockExposure = surfaceMatter.bareBedrockExposure,
        .threeDimensionalDetailAmplitudeMeters =
            static_cast<float>(3.0 * threeDimensionalNyquist * cliffWallGate * threeDimensionalGate),
        .isFallbackGrey = false,
    };
    result.fluid = buildStratifiedIncisionFluidSample(macroSample.point, worldContext);
    return result;
}

} // namespace derivean::engine::terrainArchetypes::detail
