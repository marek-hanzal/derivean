#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalLocalFeatureChannels.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::terrainArchetypes {
namespace {

[[nodiscard]] bool archetypeEmitsExplicitMatterClasses(ArchetypeIdentifier identifier) noexcept {
    return identifier == ArchetypeIdentifier::OrogenicFoldBelt ||
           identifier == ArchetypeIdentifier::StratifiedFluvialIncision ||
           identifier == ArchetypeIdentifier::GlacialCryosphereTrough ||
           identifier == ArchetypeIdentifier::JointedArenitePillarField ||
           identifier == ArchetypeIdentifier::CarbonateCascadeTerrace ||
           identifier == ArchetypeIdentifier::HumusCanopyFloor || identifier == ArchetypeIdentifier::BolideImpactField;
}

[[nodiscard]] LocalFeatureArchetypeResult evaluateArchetypeChannelResult(
    ArchetypeIdentifier identifier, const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, const ArchetypeLodContext& lodContext) noexcept {
    const double horizontalFilterWidthMeters =
        detail::sanitizeNonNegativeDouble(lodContext.horizontalFilterWidthMeters);
    const double threeDimensionalGate = detail::evaluateThreeDimensionalLodGate(lodContext);
    switch (identifier) {
    case ArchetypeIdentifier::Fallback:
        return LocalFeatureArchetypeResult{};
    case ArchetypeIdentifier::MoltenSilicateOcean:
        return detail::evaluateMoltenSilicateArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                       horizontalFilterWidthMeters);
    case ArchetypeIdentifier::LiquidWaterOcean:
        return detail::evaluateLiquidWaterOceanArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                         horizontalFilterWidthMeters);
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return detail::evaluateOrogenicFoldBeltArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                         threeDimensionalGate, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return detail::evaluateStratifiedFluvialIncisionArchetype(
            queryPositionMeters, queryElevationMeters, worldContext, threeDimensionalGate, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        return detail::evaluateGlacialCryosphereTroughArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                                threeDimensionalGate, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::JointedArenitePillarField:
        return detail::evaluateJointedArenitePillarFieldArchetype(
            queryPositionMeters, queryElevationMeters, worldContext, threeDimensionalGate, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return detail::evaluateCarbonateCascadeTerraceArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                                threeDimensionalGate, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::HumusCanopyFloor:
        return detail::evaluateHumusCanopyFloorArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                         threeDimensionalGate, horizontalFilterWidthMeters);
    case ArchetypeIdentifier::BolideImpactField:
        return detail::evaluateBolideImpactFieldArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                          threeDimensionalGate, horizontalFilterWidthMeters);
    }
    return LocalFeatureArchetypeResult{};
}

} // namespace

LocalFeatureArchetypeResult evaluateLocalFeatureArchetype(const core::Vector3Double& queryPositionMeters,
                                                          const WorldArchetypeContext& worldContext,
                                                          const RegionalArchetypeWeights& regionalWeights,
                                                          const ArchetypeLodContext& lodContext,
                                                          const ArchetypeDebugSettings& debugSettings) noexcept {
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const double queryRadialMeters =
        core::finitePosition(queryPositionMeters) ? core::computeVectorLength(queryPositionMeters) : planetRadiusMeters;
    const double queryElevationMeters = queryRadialMeters - planetRadiusMeters;

    const ArchetypeVolumeSample fallbackVolume =
        detail::buildRawFallbackVolumeSample(queryElevationMeters, worldContext);
    LocalFeatureArchetypeResult output{.volume = fallbackVolume};
    output.fluid.isFallback = regionalWeights.isFallback;

    if (debugSettings.forceFallbackMode || !debugSettings.enableLocalLayer) {
        output.volume.isFallbackGrey = true;
        output.fluid = ArchetypeFluidSample{.isFallback = true};
        if (!debugSettings.enableVolumeChannel) {
            output.volume = ArchetypeVolumeSample{.signedDistanceMeters = fallbackVolume.signedDistanceMeters,
                                                  .isFallbackGrey = true};
        }
        return output;
    }

    std::array<LocalFeatureArchetypeResult, archetypeIdentifierCount> channelResults{};
    bool hasAnyActiveArchetype = false;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        if (identifier == ArchetypeIdentifier::Fallback) {
            continue;
        }
        const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
        if (regionalWeights.weights[slotIndex] > 0.0f) {
            hasAnyActiveArchetype = true;
            channelResults[slotIndex] = evaluateArchetypeChannelResult(identifier, queryPositionMeters,
                                                                       queryElevationMeters, worldContext, lodContext);
        }
    }

    if (!debugSettings.enableVolumeChannel) {
        output.volume = ArchetypeVolumeSample{
            .signedDistanceMeters = fallbackVolume.signedDistanceMeters,
            .isFallbackGrey = regionalWeights.isFallback,
        };
    } else if (hasAnyActiveArchetype) {
        const float fallbackWeight = regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)];
        double signedDistanceSum = static_cast<double>(fallbackWeight) * fallbackVolume.signedDistanceMeters;
        glm::vec3 linearAlbedoSum = fallbackVolume.linearAlbedoRgb * fallbackWeight;
        float roughnessSum = fallbackVolume.roughness * fallbackWeight;
        float temperatureSum = fallbackVolume.temperatureKelvin * fallbackWeight;
        float moltenCrustSum = 0.0f;
        float wetnessSum = 0.0f;
        float biogenicCarbonateSum = fallbackVolume.biogenicCarbonateFraction * fallbackWeight;
        float snowIceCoverSum = 0.0f;
        float bareBedrockSum = 0.0f;
        float stratigraphicPhaseSum = 0.5f * fallbackWeight;
        float threeDimensionalAmplitudeSum = 0.0f;

        for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
            if (identifier == ArchetypeIdentifier::Fallback) {
                continue;
            }
            const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
            const float weight = regionalWeights.weights[slotIndex];
            if (!(weight > 0.0f)) {
                continue;
            }
            const ArchetypeVolumeSample& channelVolume = channelResults[slotIndex].volume;
            signedDistanceSum += static_cast<double>(weight) * channelVolume.signedDistanceMeters;
            linearAlbedoSum += channelVolume.linearAlbedoRgb * weight;
            roughnessSum += channelVolume.roughness * weight;
            temperatureSum += channelVolume.temperatureKelvin * weight;
            moltenCrustSum += channelVolume.moltenCrustWeight * weight;
            wetnessSum += channelVolume.wetnessFraction * weight;
            biogenicCarbonateSum += channelVolume.biogenicCarbonateFraction * weight;
            snowIceCoverSum += channelVolume.snowIceCoverFraction * weight;
            bareBedrockSum += channelVolume.bareBedrockExposure * weight;
            stratigraphicPhaseSum += channelVolume.stratigraphicBandPhase * weight;
            threeDimensionalAmplitudeSum += channelVolume.threeDimensionalDetailAmplitudeMeters * weight;
        }

        output.volume.signedDistanceMeters = signedDistanceSum;
        output.volume.linearAlbedoRgb = detail::sanitizeLinearAlbedoRgb(linearAlbedoSum);
        output.volume.roughness = roughnessSum;
        output.volume.temperatureKelvin = temperatureSum;
        output.volume.moltenCrustWeight = moltenCrustSum;
        output.volume.wetnessFraction = wetnessSum;
        output.volume.biogenicCarbonateFraction = biogenicCarbonateSum;
        output.volume.snowIceCoverFraction = snowIceCoverSum;
        output.volume.bareBedrockExposure = bareBedrockSum;
        output.volume.stratigraphicBandPhase = stratigraphicPhaseSum;
        output.volume.threeDimensionalDetailAmplitudeMeters = threeDimensionalAmplitudeSum;
        if (archetypeEmitsExplicitMatterClasses(regionalWeights.primaryIdentifier)) {
            const ArchetypeVolumeSample& primaryVolume =
                channelResults[archetypeIdentifierIndex(regionalWeights.primaryIdentifier)].volume;
            output.volume.primaryMatterClass = primaryVolume.primaryMatterClass;
            output.volume.secondaryMatterClass = primaryVolume.secondaryMatterClass;
            output.volume.secondaryMatterBlend = primaryVolume.secondaryMatterBlend;
        }
        output.volume.isFallbackGrey = regionalWeights.isFallback;
    }

    const std::size_t moltenSlot = archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean);
    const std::size_t waterSlot = archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean);
    if (debugSettings.enableFluidChannel) {
        if (regionalWeights.weights[moltenSlot] > 0.0f && channelResults[moltenSlot].fluid.hasFluid &&
            regionalWeights.weights[moltenSlot] >= regionalWeights.weights[waterSlot]) {
            output.fluid = channelResults[moltenSlot].fluid;
        } else if (regionalWeights.weights[waterSlot] > 0.0f && channelResults[waterSlot].fluid.hasFluid) {
            output.fluid = channelResults[waterSlot].fluid;
        } else {
            ArchetypeFluidSample bestTerrestrialFluid{.isFallback = regionalWeights.isFallback};
            float bestFluidWeight = 0.0f;
            float bestReferenceWeight = 0.0f;
            for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
                if (identifier == ArchetypeIdentifier::Fallback ||
                    identifier == ArchetypeIdentifier::MoltenSilicateOcean ||
                    identifier == ArchetypeIdentifier::LiquidWaterOcean) {
                    continue;
                }
                const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
                const float weight = regionalWeights.weights[slotIndex];
                if (!(weight > 0.0f)) {
                    continue;
                }
                const ArchetypeFluidSample& candidateFluid = channelResults[slotIndex].fluid;
                if (candidateFluid.hasFluid && weight > bestFluidWeight) {
                    bestFluidWeight = weight;
                    bestTerrestrialFluid = candidateFluid;
                } else if (bestFluidWeight <= 0.0f && weight > bestReferenceWeight &&
                           (candidateFluid.opticalAbsorptionRgb.r + candidateFluid.opticalAbsorptionRgb.g +
                            candidateFluid.opticalAbsorptionRgb.b) > 1.0e-5f) {
                    bestReferenceWeight = weight;
                    bestTerrestrialFluid = candidateFluid;
                }
            }
            output.fluid = bestTerrestrialFluid;
        }
    } else {
        output.fluid = ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
    }

    if (debugSettings.enableVolumeChannel) {
        applyLiveSurficialArchetypeModifiers(worldContext, regionalWeights, output.fluid, output.volume);
    }
    return output;
}

} // namespace derivean::engine::terrainArchetypes
