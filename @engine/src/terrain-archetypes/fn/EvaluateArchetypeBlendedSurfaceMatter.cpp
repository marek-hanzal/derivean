#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalArchetypeSurfaceMatterDispatch.hpp"
#include "terrain-archetypes/fn/InternalBolideTileCraterCache.hpp"
#include "terrain-archetypes/fn/InternalMoltenCrustSlabField.hpp"

#include <algorithm>
#include <cstddef>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

ArchetypeVolumeSample evaluateBlendedArchetypeSurfaceMatterFromHeightfield(
    const core::Vector3Double& queryWorldPositionMeters, double fineElevationMeters, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, const ArchetypeCachedPointSample* cachedPoint,
    const PreparedBolideTileCraterList* preparedBolideCraters) noexcept {
    const double baseTemperatureKelvin =
        detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const float lapseTemperatureKelvin = static_cast<float>(
        std::max(baseTemperatureKelvin - 0.0065 * (fineElevationMeters - worldContext.elevationMeters), 50.0));
    const float fallbackWeight = regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)];

    glm::vec3 linearAlbedoSum = fallbackLinearAlbedoRgb * fallbackWeight;
    float roughnessSum = fallbackSurfaceRoughness * fallbackWeight;
    float temperatureSum = static_cast<float>(baseTemperatureKelvin) * fallbackWeight;
    float wetnessSum = 0.0f;
    float snowIceCoverSum = 0.0f;
    float stratigraphicPhaseSum = 0.5f * fallbackWeight;
    ArchetypeVolumeSample blendedVolume{
        .biogenicCarbonateFraction =
            static_cast<float>(detail::sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .isFallbackGrey = regionalWeights.isFallback,
    };

    const bool hasCachedPrimary = cachedPoint != nullptr && cachedPoint->valid;
    bool hasOceanOrMoltenFluid = false;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        if (identifier == ArchetypeIdentifier::Fallback) {
            continue;
        }
        const float weight = regionalWeights.weights[archetypeIdentifierIndex(identifier)];
        if (!(weight > 0.0f)) {
            continue;
        }

        if (identifier == ArchetypeIdentifier::MoltenSilicateOcean) {
            const double liquidFraction = detail::sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);
            const double temperature =
                detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, silicateSolidusTemperatureKelvin);
            const double effectiveSlabDetailBudget =
                std::clamp(1.0 - detail::evaluateHermiteSmoothStep(
                                     moltenCrustReliefFilterFadeStartMeters, moltenCrustReliefFilterFadeEndMeters,
                                     detail::sanitizeNonNegativeDouble(horizontalFilterWidthMeters)),
                           0.0, 1.0);
            const detail::MoltenCrustSlabFieldSample slabSample = detail::evaluateMoltenCrustSlabFieldSample(
                queryWorldPositionMeters, worldContext.planetRadiusMeters, worldContext.planetSeed, temperature,
                liquidFraction, effectiveSlabDetailBudget);
            linearAlbedoSum += slabSample.linearAlbedoRgb * weight;
            roughnessSum += slabSample.roughness * weight;
            temperatureSum += static_cast<float>(slabSample.surfaceTemperatureKelvin) * weight;
            stratigraphicPhaseSum += 0.5f * weight;
            hasOceanOrMoltenFluid = hasOceanOrMoltenFluid || (liquidFraction > moltenSilicateMinimumLiquidFraction ||
                                                              temperature >= silicateSolidusTemperatureKelvin);
            continue;
        }

        if (identifier == ArchetypeIdentifier::LiquidWaterOcean) {
            const glm::vec3 drySeabedAlbedoRgb = detail::evaluateDataDrivenLithologyAlbedoRgb(
                worldContext.basaltFraction, worldContext.felsicFraction, worldContext.carbonateFraction,
                worldContext.biogenicCarbonateFraction);
            const glm::vec3 submergedSeabedAlbedoRgb = detail::sanitizeLinearAlbedoRgb(
                surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(drySeabedAlbedoRgb, 1.0));
            linearAlbedoSum += submergedSeabedAlbedoRgb * weight;
            roughnessSum += submergedSeabedRoughness * weight;
            temperatureSum += static_cast<float>(baseTemperatureKelvin) * weight;
            wetnessSum += weight;
            stratigraphicPhaseSum += 0.5f * weight;
            hasOceanOrMoltenFluid =
                hasOceanOrMoltenFluid ||
                (detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters) >= liquidWaterMinimumDepthMeters);
            continue;
        }

        ArchetypeThreeDimensionalDetailSample matter{};
        if (hasCachedPrimary && cachedPoint->cachedIdentifier == identifier) {
            RegionalArchetypeWeights singleWeights{};
            singleWeights.primaryIdentifier = identifier;
            singleWeights.isFallback = false;
            singleWeights.weights[archetypeIdentifierIndex(identifier)] = 1.0f;
            matter = evaluateArchetypeThreeDimensionalSurfaceMatterFromCachedPoint(
                queryWorldPositionMeters, fineElevationMeters, fineElevationMeters, worldContext.unitDirection,
                upwardNormalCosine, worldContext, singleWeights, horizontalFilterWidthMeters, *cachedPoint);
        } else if (identifier == ArchetypeIdentifier::BolideImpactField && preparedBolideCraters != nullptr &&
                   preparedBolideCraters->valid) {
            const auto& frames =
                detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::bolideImpactFrameSeedSalt);
            const auto pointSample = detail::evaluateBolideImpactPointPrepared(
                worldContext.unitDirection, worldContext, horizontalFilterWidthMeters, frames, *preparedBolideCraters);
            matter = detail::evaluateArchetypeSurfaceMatterFromPointSample(
                queryWorldPositionMeters, fineElevationMeters, upwardNormalCosine, worldContext, pointSample);
        } else {
            RegionalArchetypeWeights singleWeights{};
            singleWeights.primaryIdentifier = identifier;
            singleWeights.isFallback = false;
            singleWeights.weights[archetypeIdentifierIndex(identifier)] = 1.0f;
            matter = evaluateArchetypeThreeDimensionalSurfaceMatter(
                queryWorldPositionMeters, fineElevationMeters, fineElevationMeters, worldContext.unitDirection,
                upwardNormalCosine, worldContext, singleWeights, horizontalFilterWidthMeters);
        }

        linearAlbedoSum += matter.linearAlbedoRgb * weight;
        roughnessSum += matter.roughness * weight;
        temperatureSum += lapseTemperatureKelvin * weight;
        wetnessSum += matter.wetnessFraction * weight;
        snowIceCoverSum += matter.snowIceCoverFraction * weight;
        stratigraphicPhaseSum += matter.stratigraphicBandPhase * weight;
        if (identifier == regionalWeights.primaryIdentifier) {
            blendedVolume.primaryMatterClass = matter.primaryMatterClass;
            blendedVolume.secondaryMatterClass = matter.secondaryMatterClass;
            blendedVolume.secondaryMatterBlend = matter.secondaryMatterBlend;
        }
    }

    blendedVolume.linearAlbedoRgb = detail::sanitizeLinearAlbedoRgb(linearAlbedoSum);
    blendedVolume.roughness = roughnessSum;
    blendedVolume.temperatureKelvin = temperatureSum;
    blendedVolume.wetnessFraction = wetnessSum;
    blendedVolume.snowIceCoverFraction = snowIceCoverSum;
    blendedVolume.stratigraphicBandPhase = stratigraphicPhaseSum;

    const ArchetypeFluidSample fluidHint{.hasFluid = hasOceanOrMoltenFluid, .isFallback = regionalWeights.isFallback};
    applyLiveSurficialArchetypeModifiers(worldContext, regionalWeights, fluidHint, blendedVolume);
    return blendedVolume;
}

} // namespace derivean::engine::terrainArchetypes
