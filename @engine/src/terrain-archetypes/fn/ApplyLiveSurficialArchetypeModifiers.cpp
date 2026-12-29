#include "terrain-archetypes/fn/ApplyLiveSurficialArchetypeModifiers.hpp"

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>

namespace derivean::engine::terrainArchetypes {

void applyLiveSurficialArchetypeModifiers(const WorldArchetypeContext& worldContext,
                                          const RegionalArchetypeWeights& regionalWeights,
                                          const ArchetypeFluidSample& fluidSample,
                                          ArchetypeVolumeSample& volumeInOut) noexcept {
    const double temperatureKelvin =
        detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);

    // 1. Newly deposited or transported surficial material (ejecta, regolith, or fresh sediment).
    const double depositedThicknessMeters =
        detail::sanitizeNonNegativeDouble(worldContext.liveDepositedThicknessMeters);
    if (depositedThicknessMeters > 0.0) {
        volumeInOut.signedDistanceMeters -= depositedThicknessMeters;
        const float depositBlendWeight = static_cast<float>(detail::evaluateHermiteSmoothStep(
            0.0, depositedMaterialFullBlendThicknessMeters, depositedThicknessMeters));
        const glm::vec3 depositedAlbedoRgb =
            worldContext.hasLiveDepositedMaterialOverride
                ? detail::sanitizeLinearAlbedoRgb(worldContext.liveDepositedLinearAlbedoRgb)
                : detail::evaluateDataDrivenLithologyAlbedoRgb(worldContext.basaltFraction, worldContext.felsicFraction,
                                                               worldContext.carbonateFraction,
                                                               worldContext.biogenicCarbonateFraction);
        const float depositedRoughness = worldContext.hasLiveDepositedMaterialOverride
                                             ? std::clamp(worldContext.liveDepositedRoughness, 0.05f, 1.0f)
                                             : defaultSolidCrustRoughness;
        volumeInOut.linearAlbedoRgb = glm::mix(volumeInOut.linearAlbedoRgb, depositedAlbedoRgb, depositBlendWeight);
        volumeInOut.roughness = std::lerp(volumeInOut.roughness, depositedRoughness, depositBlendWeight);
    }

    // 2. Live pore moisture and rainfall wetting via Lekner & Dorf (1988) diffuse internal reflection.
    // All six regional land archetypes govern their own wet channels, damp margins, and dry crystalline/matte surfaces
    // identically across Band A and Band B/C, so baseline column pore moisture never darkens or glossifies dry alpine
    // rock, canyon strata, glacial rock, sandstone pillars, travertine lips, or forest moss across band boundaries.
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
    const float humusCanopyFloorWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::HumusCanopyFloor)];
    const float bolideImpactFieldWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::BolideImpactField)];
    const bool hasSelfManagedLandArchetypeOptics = orogenicWeight >= 0.5f || stratifiedIncisionWeight >= 0.5f ||
                                                   glacialCryosphereWeight >= 0.5f || jointedAreniteWeight >= 0.5f ||
                                                   carbonateCascadeWeight >= 0.5f || humusCanopyFloorWeight >= 0.5f ||
                                                   bolideImpactFieldWeight >= 0.5f;
    const double precipitationWetness = detail::evaluateHermiteSmoothStep(
        0.0, livePrecipitationFullWetnessRateMetersPerSecond,
        detail::sanitizeNonNegativeDouble(worldContext.livePrecipitationRateMetersPerSecond));
    const double rawMoistureWetness =
        hasSelfManagedLandArchetypeOptics
            ? precipitationWetness
            : std::max(detail::sanitizeClampedUnitDouble(worldContext.poreMoistureFraction), precipitationWetness);
    const double effectiveSurfaceTemperatureKelvin =
        std::min(temperatureKelvin, static_cast<double>(volumeInOut.temperatureKelvin));
    const double moistureWetness =
        rawMoistureWetness * (1.0 - std::clamp(static_cast<double>(volumeInOut.snowIceCoverFraction), 0.0, 1.0));
    if (!fluidSample.hasFluid && moistureWetness > 0.0 &&
        effectiveSurfaceTemperatureKelvin >= wetnessFreezingFloorTemperatureKelvin &&
        temperatureKelvin < liquidWaterSupercriticalCutoffKelvin) {
        volumeInOut.linearAlbedoRgb =
            surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(volumeInOut.linearAlbedoRgb, moistureWetness);
        const float reducedRoughness =
            std::max(wetSurfaceMinimumRoughness,
                     volumeInOut.roughness - wetSurfaceRoughnessReduction * static_cast<float>(moistureWetness));
        volumeInOut.roughness = std::min(volumeInOut.roughness, reducedRoughness);
        volumeInOut.wetnessFraction = std::max(volumeInOut.wetnessFraction, static_cast<float>(moistureWetness));
    }

    // 3. Dynamic 3D snow/ice mantle cap driven by live snowpack mass, terrestrial ice, temperature, and slope repose.
    // Land archetypes with analytical lapse-rate snow-shedding (e.g. OrogenicFoldBelt) govern their own snowpack so
    // coarse SCVT column slopes never blanket steep alpine cliffs.
    const float moltenWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)];
    const float waterWeight = regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)];
    if (moltenWeight < 0.5f && waterWeight < 0.5f && !hasSelfManagedLandArchetypeOptics &&
        temperatureKelvin <= snowFreezingUpperTemperatureKelvin) {
        const double snowThicknessFromMassMeters =
            detail::sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter) /
            snowPackBulkDensityKilogramsPerCubicMeter;
        const double terrestrialIceThicknessMeters =
            (detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters) < liquidWaterMinimumDepthMeters)
                ? (detail::sanitizeClampedUnitDouble(worldContext.surfaceIceFraction) *
                   terrestrialIceCapThicknessScaleMeters)
                : 0.0;
        const double rawSnowThicknessMeters = std::max(snowThicknessFromMassMeters, terrestrialIceThicknessMeters);
        if (rawSnowThicknessMeters > 0.0) {
            const double slopeRetention =
                1.0 -
                detail::evaluateHermiteSmoothStep(snowCapSheddingSlopeLowerGradient, snowCapSheddingSlopeUpperGradient,
                                                  detail::sanitizeNonNegativeDouble(worldContext.localSlopeGradient));
            const double thermalRetention =
                1.0 - detail::evaluateHermiteSmoothStep(snowFreezingFullTemperatureKelvin,
                                                        snowFreezingUpperTemperatureKelvin, temperatureKelvin);
            const double snowCapThicknessMeters = std::clamp(rawSnowThicknessMeters * slopeRetention * thermalRetention,
                                                             0.0, maximumSnowCapThicknessMeters);
            if (snowCapThicknessMeters > 0.0) {
                volumeInOut.snowCapThicknessMeters = static_cast<float>(snowCapThicknessMeters);
                volumeInOut.signedDistanceMeters -= snowCapThicknessMeters;
                const float snowCoverWeight = static_cast<float>(
                    detail::evaluateHermiteSmoothStep(0.0, snowCapFullOpticalThicknessMeters, snowCapThicknessMeters));
                const float glacialIceWeight = static_cast<float>(detail::evaluateHermiteSmoothStep(
                    snowCapGlacialCompactionStartMeters, snowCapGlacialCompactionFullMeters, snowCapThicknessMeters));
                const glm::vec3 mantleCapAlbedoRgb =
                    glm::mix(snowCapLinearAlbedoRgb, glacialIceCapLinearAlbedoRgb, glacialIceWeight);
                const float mantleCapRoughness =
                    std::lerp(snowCapSurfaceRoughness, glacialIceCapSurfaceRoughness, glacialIceWeight);
                volumeInOut.linearAlbedoRgb =
                    glm::mix(volumeInOut.linearAlbedoRgb, mantleCapAlbedoRgb, snowCoverWeight);
                volumeInOut.roughness = std::lerp(volumeInOut.roughness, mantleCapRoughness, snowCoverWeight);
                volumeInOut.snowIceCoverFraction = std::max(volumeInOut.snowIceCoverFraction, snowCoverWeight);
                volumeInOut.wetnessFraction *= (1.0f - snowCoverWeight);
            }
        }
    }
}

} // namespace derivean::engine::terrainArchetypes
