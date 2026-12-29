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

    if (!debugSettings.enableVolumeChannel) {
        output.volume = ArchetypeVolumeSample{
            .signedDistanceMeters = fallbackVolume.signedDistanceMeters,
            .isFallbackGrey = regionalWeights.isFallback,
        };
    } else if (moltenWeight > 0.0f || waterWeight > 0.0f) {
        output.volume.signedDistanceMeters =
            static_cast<double>(fallbackWeight) * fallbackVolume.signedDistanceMeters +
            static_cast<double>(moltenWeight) * moltenResult.volume.signedDistanceMeters +
            static_cast<double>(waterWeight) * waterResult.volume.signedDistanceMeters;
        output.volume.linearAlbedoRgb = detail::sanitizeLinearAlbedoRgb(
            fallbackVolume.linearAlbedoRgb * fallbackWeight + moltenResult.volume.linearAlbedoRgb * moltenWeight +
            waterResult.volume.linearAlbedoRgb * waterWeight);
        output.volume.roughness = fallbackVolume.roughness * fallbackWeight +
                                  moltenResult.volume.roughness * moltenWeight +
                                  waterResult.volume.roughness * waterWeight;
        output.volume.temperatureKelvin = fallbackVolume.temperatureKelvin * fallbackWeight +
                                          moltenResult.volume.temperatureKelvin * moltenWeight +
                                          waterResult.volume.temperatureKelvin * waterWeight;
        output.volume.moltenCrustWeight = moltenResult.volume.moltenCrustWeight * moltenWeight;
        output.volume.wetnessFraction = waterResult.volume.wetnessFraction * waterWeight;
        output.volume.biogenicCarbonateFraction = fallbackVolume.biogenicCarbonateFraction * fallbackWeight +
                                                  waterResult.volume.biogenicCarbonateFraction * waterWeight;
        output.volume.isFallbackGrey = regionalWeights.isFallback;
    }

    if (debugSettings.enableFluidChannel) {
        if (moltenWeight > 0.0f && moltenResult.fluid.hasFluid && moltenWeight >= waterWeight) {
            output.fluid = moltenResult.fluid;
        } else if (waterWeight > 0.0f && waterResult.fluid.hasFluid) {
            output.fluid = waterResult.fluid;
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
