#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalLocalFeatureChannels.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>

namespace derivean::engine::terrainArchetypes {

LocalFeatureArchetypeResult evaluateLocalFeatureArchetype(const core::Vector3Double& queryPositionMeters,
                                                          const WorldArchetypeContext& worldContext,
                                                          const RegionalArchetypeWeights& regionalWeights,
                                                          const ArchetypeDetailBudget& detailBudget,
                                                          const ArchetypeDebugSettings& debugSettings) noexcept {
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const double queryRadialMeters =
        core::finitePosition(queryPositionMeters) ? core::computeVectorLength(queryPositionMeters) : planetRadiusMeters;
    const double queryElevationMeters = queryRadialMeters - planetRadiusMeters;
    const double clampedDetailBudget = detail::sanitizeClampedUnitDouble(detailBudget.detailBudget);
    const double horizontalFilterWidthMeters =
        detail::sanitizeNonNegativeDouble(detailBudget.horizontalFilterWidthMeters);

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

    const float fallbackWeight = regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)];
    const float moltenWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)];
    const float waterWeight = regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)];
    const float orogenicWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::OrogenicFoldBelt)];
    const float stratifiedIncisionWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)];
    const float glacialCryosphereWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::GlacialCryosphereTrough)];
    const float jointedAreniteWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::JointedArenitePillarField)];
    const float carbonateCascadeWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::CarbonateCascadeTerrace)];

    const LocalFeatureArchetypeResult moltenResult =
        moltenWeight > 0.0f
            ? detail::evaluateMoltenSilicateArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                      clampedDetailBudget, horizontalFilterWidthMeters)
            : LocalFeatureArchetypeResult{};
    const LocalFeatureArchetypeResult waterResult =
        waterWeight > 0.0f
            ? detail::evaluateLiquidWaterOceanArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                        clampedDetailBudget, horizontalFilterWidthMeters)
            : LocalFeatureArchetypeResult{};
    const LocalFeatureArchetypeResult orogenicResult =
        orogenicWeight > 0.0f
            ? detail::evaluateOrogenicFoldBeltArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                        clampedDetailBudget, horizontalFilterWidthMeters)
            : LocalFeatureArchetypeResult{};
    const LocalFeatureArchetypeResult stratifiedIncisionResult =
        stratifiedIncisionWeight > 0.0f
            ? detail::evaluateStratifiedFluvialIncisionArchetype(queryPositionMeters, queryElevationMeters,
                                                                 worldContext, clampedDetailBudget,
                                                                 horizontalFilterWidthMeters)
            : LocalFeatureArchetypeResult{};
    const LocalFeatureArchetypeResult glacialCryosphereResult =
        glacialCryosphereWeight > 0.0f
            ? detail::evaluateGlacialCryosphereTroughArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                               clampedDetailBudget, horizontalFilterWidthMeters)
            : LocalFeatureArchetypeResult{};
    const LocalFeatureArchetypeResult jointedAreniteResult =
        jointedAreniteWeight > 0.0f
            ? detail::evaluateJointedArenitePillarFieldArchetype(queryPositionMeters, queryElevationMeters,
                                                                 worldContext, clampedDetailBudget,
                                                                 horizontalFilterWidthMeters)
            : LocalFeatureArchetypeResult{};
    const LocalFeatureArchetypeResult carbonateCascadeResult =
        carbonateCascadeWeight > 0.0f
            ? detail::evaluateCarbonateCascadeTerraceArchetype(queryPositionMeters, queryElevationMeters, worldContext,
                                                               clampedDetailBudget, horizontalFilterWidthMeters)
            : LocalFeatureArchetypeResult{};

    if (!debugSettings.enableVolumeChannel) {
        output.volume = ArchetypeVolumeSample{
            .signedDistanceMeters = fallbackVolume.signedDistanceMeters,
            .isFallbackGrey = regionalWeights.isFallback,
        };
    } else if (moltenWeight > 0.0f || waterWeight > 0.0f || orogenicWeight > 0.0f ||
               stratifiedIncisionWeight > 0.0f || glacialCryosphereWeight > 0.0f || jointedAreniteWeight > 0.0f ||
               carbonateCascadeWeight > 0.0f) {
        output.volume.signedDistanceMeters =
            static_cast<double>(fallbackWeight) * fallbackVolume.signedDistanceMeters +
            static_cast<double>(moltenWeight) * moltenResult.volume.signedDistanceMeters +
            static_cast<double>(waterWeight) * waterResult.volume.signedDistanceMeters +
            static_cast<double>(orogenicWeight) * orogenicResult.volume.signedDistanceMeters +
            static_cast<double>(stratifiedIncisionWeight) * stratifiedIncisionResult.volume.signedDistanceMeters +
            static_cast<double>(glacialCryosphereWeight) * glacialCryosphereResult.volume.signedDistanceMeters +
            static_cast<double>(jointedAreniteWeight) * jointedAreniteResult.volume.signedDistanceMeters +
            static_cast<double>(carbonateCascadeWeight) * carbonateCascadeResult.volume.signedDistanceMeters;
        output.volume.linearAlbedoRgb = detail::sanitizeLinearAlbedoRgb(
            fallbackVolume.linearAlbedoRgb * fallbackWeight + moltenResult.volume.linearAlbedoRgb * moltenWeight +
            waterResult.volume.linearAlbedoRgb * waterWeight + orogenicResult.volume.linearAlbedoRgb * orogenicWeight +
            stratifiedIncisionResult.volume.linearAlbedoRgb * stratifiedIncisionWeight +
            glacialCryosphereResult.volume.linearAlbedoRgb * glacialCryosphereWeight +
            jointedAreniteResult.volume.linearAlbedoRgb * jointedAreniteWeight +
            carbonateCascadeResult.volume.linearAlbedoRgb * carbonateCascadeWeight);
        output.volume.roughness = fallbackVolume.roughness * fallbackWeight +
                                  moltenResult.volume.roughness * moltenWeight +
                                  waterResult.volume.roughness * waterWeight +
                                  orogenicResult.volume.roughness * orogenicWeight +
                                  stratifiedIncisionResult.volume.roughness * stratifiedIncisionWeight +
                                  glacialCryosphereResult.volume.roughness * glacialCryosphereWeight +
                                  jointedAreniteResult.volume.roughness * jointedAreniteWeight +
                                  carbonateCascadeResult.volume.roughness * carbonateCascadeWeight;
        output.volume.temperatureKelvin =
            fallbackVolume.temperatureKelvin * fallbackWeight +
            moltenResult.volume.temperatureKelvin * moltenWeight +
            waterResult.volume.temperatureKelvin * waterWeight +
            orogenicResult.volume.temperatureKelvin * orogenicWeight +
            stratifiedIncisionResult.volume.temperatureKelvin * stratifiedIncisionWeight +
            glacialCryosphereResult.volume.temperatureKelvin * glacialCryosphereWeight +
            jointedAreniteResult.volume.temperatureKelvin * jointedAreniteWeight +
            carbonateCascadeResult.volume.temperatureKelvin * carbonateCascadeWeight;
        output.volume.moltenCrustWeight = moltenResult.volume.moltenCrustWeight * moltenWeight;
        output.volume.wetnessFraction = waterResult.volume.wetnessFraction * waterWeight +
                                        stratifiedIncisionResult.volume.wetnessFraction * stratifiedIncisionWeight +
                                        jointedAreniteResult.volume.wetnessFraction * jointedAreniteWeight +
                                        carbonateCascadeResult.volume.wetnessFraction * carbonateCascadeWeight;
        output.volume.biogenicCarbonateFraction =
            fallbackVolume.biogenicCarbonateFraction * fallbackWeight +
            waterResult.volume.biogenicCarbonateFraction * waterWeight +
            orogenicResult.volume.biogenicCarbonateFraction * orogenicWeight +
            stratifiedIncisionResult.volume.biogenicCarbonateFraction * stratifiedIncisionWeight +
            glacialCryosphereResult.volume.biogenicCarbonateFraction * glacialCryosphereWeight +
            jointedAreniteResult.volume.biogenicCarbonateFraction * jointedAreniteWeight +
            carbonateCascadeResult.volume.biogenicCarbonateFraction * carbonateCascadeWeight;
        output.volume.snowIceCoverFraction =
            orogenicResult.volume.snowIceCoverFraction * orogenicWeight +
            glacialCryosphereResult.volume.snowIceCoverFraction * glacialCryosphereWeight;
        output.volume.bareBedrockExposure =
            orogenicResult.volume.bareBedrockExposure * orogenicWeight +
            stratifiedIncisionResult.volume.bareBedrockExposure * stratifiedIncisionWeight +
            glacialCryosphereResult.volume.bareBedrockExposure * glacialCryosphereWeight +
            jointedAreniteResult.volume.bareBedrockExposure * jointedAreniteWeight +
            carbonateCascadeResult.volume.bareBedrockExposure * carbonateCascadeWeight;
        const float nonStratifiedWeight =
            std::max(0.0f, 1.0f - orogenicWeight - stratifiedIncisionWeight - glacialCryosphereWeight -
                               jointedAreniteWeight - carbonateCascadeWeight);
        output.volume.stratigraphicBandPhase =
            0.5f * nonStratifiedWeight + orogenicResult.volume.stratigraphicBandPhase * orogenicWeight +
            stratifiedIncisionResult.volume.stratigraphicBandPhase * stratifiedIncisionWeight +
            glacialCryosphereResult.volume.stratigraphicBandPhase * glacialCryosphereWeight +
            jointedAreniteResult.volume.stratigraphicBandPhase * jointedAreniteWeight +
            carbonateCascadeResult.volume.stratigraphicBandPhase * carbonateCascadeWeight;
        output.volume.threeDimensionalDetailAmplitudeMeters =
            orogenicResult.volume.threeDimensionalDetailAmplitudeMeters * orogenicWeight +
            stratifiedIncisionResult.volume.threeDimensionalDetailAmplitudeMeters * stratifiedIncisionWeight +
            glacialCryosphereResult.volume.threeDimensionalDetailAmplitudeMeters * glacialCryosphereWeight +
            jointedAreniteResult.volume.threeDimensionalDetailAmplitudeMeters * jointedAreniteWeight +
            carbonateCascadeResult.volume.threeDimensionalDetailAmplitudeMeters * carbonateCascadeWeight;
        if (regionalWeights.primaryIdentifier == ArchetypeIdentifier::OrogenicFoldBelt) {
            output.volume.primaryMatterClass = orogenicResult.volume.primaryMatterClass;
            output.volume.secondaryMatterClass = orogenicResult.volume.secondaryMatterClass;
            output.volume.secondaryMatterBlend = orogenicResult.volume.secondaryMatterBlend;
        } else if (regionalWeights.primaryIdentifier == ArchetypeIdentifier::StratifiedFluvialIncision) {
            output.volume.primaryMatterClass = stratifiedIncisionResult.volume.primaryMatterClass;
            output.volume.secondaryMatterClass = stratifiedIncisionResult.volume.secondaryMatterClass;
            output.volume.secondaryMatterBlend = stratifiedIncisionResult.volume.secondaryMatterBlend;
        } else if (regionalWeights.primaryIdentifier == ArchetypeIdentifier::GlacialCryosphereTrough) {
            output.volume.primaryMatterClass = glacialCryosphereResult.volume.primaryMatterClass;
            output.volume.secondaryMatterClass = glacialCryosphereResult.volume.secondaryMatterClass;
            output.volume.secondaryMatterBlend = glacialCryosphereResult.volume.secondaryMatterBlend;
        } else if (regionalWeights.primaryIdentifier == ArchetypeIdentifier::JointedArenitePillarField) {
            output.volume.primaryMatterClass = jointedAreniteResult.volume.primaryMatterClass;
            output.volume.secondaryMatterClass = jointedAreniteResult.volume.secondaryMatterClass;
            output.volume.secondaryMatterBlend = jointedAreniteResult.volume.secondaryMatterBlend;
        } else if (regionalWeights.primaryIdentifier == ArchetypeIdentifier::CarbonateCascadeTerrace) {
            output.volume.primaryMatterClass = carbonateCascadeResult.volume.primaryMatterClass;
            output.volume.secondaryMatterClass = carbonateCascadeResult.volume.secondaryMatterClass;
            output.volume.secondaryMatterBlend = carbonateCascadeResult.volume.secondaryMatterBlend;
        }
        output.volume.isFallbackGrey = regionalWeights.isFallback;
    }

    if (debugSettings.enableFluidChannel) {
        if (moltenWeight > 0.0f && moltenResult.fluid.hasFluid && moltenWeight >= waterWeight) {
            output.fluid = moltenResult.fluid;
        } else if (waterWeight > 0.0f && waterResult.fluid.hasFluid) {
            output.fluid = waterResult.fluid;
        } else if (stratifiedIncisionWeight > 0.0f && stratifiedIncisionResult.fluid.hasFluid) {
            output.fluid = stratifiedIncisionResult.fluid;
        } else {
            output.fluid = ArchetypeFluidSample{.isFallback = regionalWeights.isFallback};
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
