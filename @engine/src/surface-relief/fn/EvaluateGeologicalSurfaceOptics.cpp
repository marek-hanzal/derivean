#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/InternalGeologicalBiosphereOptics.hpp"
#include "surface-relief/fn/InternalGeologicalCryosphereOptics.hpp"
#include "surface-relief/fn/InternalGeologicalLandformOptics.hpp"
#include "surface-relief/fn/InternalGeologicalLithologyOptics.hpp"
#include "surface-relief/fn/InternalGeologicalMineralNoise.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

[[nodiscard]] double mixDouble(double first, double second, double weight) noexcept {
    return first + weight * (second - first);
}

} // namespace

GeologicalSurfaceOpticsSample evaluateGeologicalSurfaceOptics(const GeologicalSurfaceOpticsQuery& query) noexcept {
    GeologicalSurfaceOpticsSample output{};
    if (!std::isfinite(query.surfaceTemperatureKelvin) || !std::isfinite(query.liquidMassFraction) ||
        query.surfaceTemperatureKelvin > geologicalOpticsHotGuardUpperKelvin ||
        query.liquidMassFraction > geologicalOpticsLiquidGuardUpperFraction) {
        return output;
    }

    const double temperatureFade =
        1.0 - simulation::math::evaluateSmoothStep(geologicalOpticsHotGuardLowerKelvin,
                                                   geologicalOpticsHotGuardUpperKelvin, query.surfaceTemperatureKelvin);
    const double meltFade =
        1.0 - simulation::math::evaluateSmoothStep(geologicalOpticsLiquidGuardLowerFraction,
                                                   geologicalOpticsLiquidGuardUpperFraction, query.liquidMassFraction);
    const double solidGeologyWeight = std::clamp(temperatureFade * meltFade, 0.0, 1.0);
    if (!(solidGeologyWeight > 1.0e-5)) {
        return output;
    }

    const SurfaceProcessPointSample& process = query.process;
    const double effectiveSlope =
        (query.localSlopeMagnitudeOverride >= 0.0 && std::isfinite(query.localSlopeMagnitudeOverride))
            ? std::max(0.0, query.localSlopeMagnitudeOverride)
            : std::max(0.0, static_cast<double>(process.macroSlopeMagnitude));
    const double felsicFraction = std::clamp(static_cast<double>(process.felsicSilicateFraction), 0.0, 1.0);
    const double felsicOpticalWeight = std::pow(felsicFraction, 1.35);
    const double felsicSedimentFraction = simulation::math::evaluateSmoothStep(0.15, 0.70, felsicFraction);
    const double ironFraction = std::clamp(static_cast<double>(process.surfaceIronMassFraction), 0.0, 1.0);
    const detail::BandLimitedMineralNoiseSample mineralNoiseSample = detail::evaluateBandLimitedMineralNoise(query);

    const double precipitation = query.hasSurfaceHydrosphere
                                     ? std::max(0.0, static_cast<double>(process.grossPrecipitationMetersPerSecond))
                                     : 0.0;
    const bool hasActiveRainfall = precipitation > 1.0e-12;
    const double aridity =
        hasActiveRainfall ? std::clamp(static_cast<double>(process.budykoAridityIndex), 0.0, 100.0) : 100.0;
    const double precipitationSupply = simulation::math::evaluateSmoothStep(
        snowPrecipitationSupplyLowerMetersPerSecond, snowPrecipitationSupplyUpperMetersPerSecond, precipitation);
    const double humidFactor =
        hasActiveRainfall ? (1.0 - simulation::math::evaluateSmoothStep(0.7, 2.5, aridity)) * precipitationSupply : 0.0;
    const double aridFactor = query.hasAtmosphere ? simulation::math::evaluateSmoothStep(1.2, 4.0, aridity) : 0.0;
    const double runoffDischarge = query.hasSurfaceHydrosphere
                                       ? std::max(0.0, static_cast<double>(process.runoffDischargeCubicMetersPerSecond))
                                       : 0.0;
    const double runoffNormalized = std::clamp(
        std::log1p(runoffDischarge / riparianReferenceRunoffDischargeCubicMetersPerSecond) / std::log1p(200.0), 0.0,
        1.0);
    const double sandPotential =
        query.hasAtmosphere ? std::clamp(static_cast<double>(process.sandAccumulationPotential), 0.0, 1.0) : 0.0;
    const double deflationPotential =
        query.hasAtmosphere ? std::clamp(static_cast<double>(process.deflationLagPotential), 0.0, 1.0) : 0.0;

    const double flatness = 1.0 - simulation::math::evaluateSmoothStep(0.12, 0.42, effectiveSlope);
    const double slopeExposure = simulation::math::evaluateSmoothStep(
        bedrockExposureSlopeLowerGradient, bedrockExposureSlopeUpperGradient, effectiveSlope);
    const double tectonicStrainSignal = simulation::math::evaluateSmoothStep(
        0.15, 1.20,
        std::abs(static_cast<double>(process.signedConvergencePerSecond)) / tectonicConvergenceExposureScalePerSecond);
    const double damageSignal = std::max(std::clamp(static_cast<double>(process.brittleDamage), 0.0, 1.0),
                                         std::clamp(static_cast<double>(process.maximumIncidentEdgeDamage), 0.0, 1.0));
    const double tectonicExposure = std::clamp(0.45 * damageSignal + 0.35 * tectonicStrainSignal, 0.0, 0.75);
    const double rawBedrockExposure = std::clamp(
        std::max(slopeExposure, 0.55 * slopeExposure + 0.45 * std::max(tectonicExposure, 0.40 * deflationPotential)),
        0.0, 1.0);
    const double evaporiteThicknessMeters = std::max(0.0, static_cast<double>(process.evaporiteThicknessMeters));
    const double thicknessEvaporiteWeight = simulation::math::evaluateSmoothStep(0.2, 4.0, evaporiteThicknessMeters);
    const double burialSuppression = flatness * std::clamp(0.85 * sandPotential + 0.90 * thicknessEvaporiteWeight +
                                                               0.45 * humidFactor * runoffNormalized,
                                                           0.0, 0.92);
    const double landformBedrockBoost = std::clamp(static_cast<double>(query.landform.exposedBedrockBoost), 0.0, 1.0);
    const double landformYardangScour = std::clamp(static_cast<double>(query.landform.yardangScourWeight), 0.0, 1.0);
    const double landformShorePlatform = std::clamp(static_cast<double>(query.landform.shorePlatformWeight), 0.0, 1.0);
    double exposedBedrockStrata =
        std::clamp(std::max({rawBedrockExposure * (1.0 - burialSuppression), landformBedrockBoost,
                             0.85 * landformShorePlatform, 0.80 * landformYardangScour}),
                   0.0, 1.0);

    const detail::GeologicalLithologyBedrockAndSand lithology = detail::evaluateGeologicalLithologyBedrockAndSand(
        query, mineralNoiseSample, felsicOpticalWeight, felsicSedimentFraction, ironFraction, humidFactor, aridFactor,
        exposedBedrockStrata);
    if (query.isSubmerged) {
        return detail::evaluateSubmergedGeologicalOptics(
            query, effectiveSlope, solidGeologyWeight, lithology.baseBedrockAlbedo, lithology.baseBedrockRoughness,
            lithology.baseBedrockGrainScale, lithology.waveSortedSandAlbedo, lithology.waveSortedSandRoughness,
            lithology.waveSortedSandGrainScale);
    }

    const double basaltFreshness = std::clamp(static_cast<double>(process.basaltFreshness), 0.0, 1.0);
    const double weatheringIntensity =
        (query.hasAtmosphere ? std::clamp(0.40 + 0.45 * humidFactor + 0.35 * aridFactor, 0.0, 0.90) : 0.25) *
        (1.0 - 0.85 * basaltFreshness);
    const glm::vec3 maficMantleAlbedo =
        glm::mix(freshMaficBasaltAlbedoRgb, weatheredMaficRegolithAlbedoRgb, static_cast<float>(weatheringIntensity));
    glm::vec3 mantleAlbedo =
        glm::mix(maficMantleAlbedo, lithology.felsicMantleGraniteAlbedo, static_cast<float>(felsicOpticalWeight)) *
        lithology.mineralTintRgb;
    double mantleRoughness =
        mixDouble(mixDouble(freshMaficBasaltRoughness, weatheredMaficRegolithRoughness, weatheringIntensity),
                  felsicGraniteRoughness, felsicOpticalWeight);
    double mantleGrainScale =
        mixDouble(mixDouble(freshMaficBasaltGrainScale, weatheredMaficRegolithGrainScale, weatheringIntensity),
                  felsicGraniteGrainScale, felsicOpticalWeight);
    if (lithology.sedimentaryCoverWeight > 1.0e-4) {
        const double mantleSedimentBlend = 0.68 * lithology.sedimentaryCoverWeight;
        mantleAlbedo = glm::mix(mantleAlbedo, lithology.baseBedrockAlbedo, static_cast<float>(mantleSedimentBlend));
        mantleRoughness = mixDouble(mantleRoughness, lithology.baseBedrockRoughness, mantleSedimentBlend);
        mantleGrainScale = mixDouble(mantleGrainScale, lithology.baseBedrockGrainScale, mantleSedimentBlend);
    }

    const double aridOchreWeight =
        aridFactor * felsicSedimentFraction * flatness * 0.78 * (1.0 - 0.65 * lithology.sedimentaryCoverWeight);
    const double aridLateriteOxidation =
        simulation::math::evaluateSmoothStep(redbedOxygenationLowerPascals, redbedOxygenationUpperPascals,
                                             std::max(0.0, static_cast<double>(process.oxygenPartialPressurePascals)));
    const glm::vec3 aridMantleOchreTarget =
        glm::mix(anoxicAridLateriteDrabAlbedoRgb, aridSandstoneOchreAlbedoRgb,
                 static_cast<float>(aridLateriteOxidation * (1.0 - 0.85 * basaltFreshness)));
    mantleAlbedo =
        glm::mix(mantleAlbedo, aridMantleOchreTarget * lithology.mineralTintRgb, static_cast<float>(aridOchreWeight));
    mantleRoughness = mixDouble(mantleRoughness, aridSandstoneOchreRoughness, aridOchreWeight);
    mantleGrainScale = mixDouble(mantleGrainScale, aridSandstoneOchreGrainScale, aridOchreWeight);

    const double humidClayWeight = humidFactor * (0.45 + 0.55 * runoffNormalized) * (0.35 + 0.65 * flatness) * 0.72;
    const glm::vec3 humidLoamTarget = glm::mix(weatheredMaficRegolithAlbedoRgb * 0.90f, humidAlluvialLoamAlbedoRgb,
                                               static_cast<float>(0.35 + 0.65 * felsicOpticalWeight)) *
                                      lithology.mineralTintRgb;
    mantleAlbedo = glm::mix(mantleAlbedo, humidLoamTarget, static_cast<float>(humidClayWeight));
    mantleRoughness = mixDouble(mantleRoughness, humidAlluvialLoamRoughness, humidClayWeight);
    mantleGrainScale = mixDouble(mantleGrainScale, humidAlluvialLoamGrainScale, humidClayWeight);

    const double moraineWeight = std::clamp(static_cast<double>(query.landform.glacialMoraineWeight), 0.0, 1.0);
    if (moraineWeight > 1.0e-4) {
        const double moraineBlend = 0.78 * moraineWeight;
        mantleAlbedo = glm::mix(mantleAlbedo, glacialMoraineFlourAlbedoRgb * lithology.mineralTintRgb,
                                static_cast<float>(moraineBlend));
        mantleRoughness = mixDouble(mantleRoughness, glacialMoraineRoughness, moraineBlend);
        mantleGrainScale = mixDouble(mantleGrainScale, glacialMoraineGrainScale, moraineBlend);
    }

    const double aeolianSandWeight =
        sandPotential * (1.0 - simulation::math::evaluateSmoothStep(0.25, 0.65, effectiveSlope)) * 0.90;
    mantleAlbedo = glm::mix(mantleAlbedo, lithology.waveSortedSandAlbedo, static_cast<float>(aeolianSandWeight));
    mantleRoughness = mixDouble(mantleRoughness, lithology.waveSortedSandRoughness, aeolianSandWeight);
    mantleGrainScale = mixDouble(mantleGrainScale, lithology.waveSortedSandGrainScale, aeolianSandWeight);

    const double deflationLagWeight =
        std::clamp(0.75 * deflationPotential + 0.55 * ironFraction * (0.35 + 0.65 * deflationPotential), 0.0, 0.85) *
        (1.0 - 0.85 * aeolianSandWeight);
    mantleAlbedo = glm::mix(mantleAlbedo, deflationIronLagAlbedoRgb * lithology.mineralTintRgb,
                            static_cast<float>(deflationLagWeight));
    mantleRoughness = mixDouble(mantleRoughness, deflationIronLagRoughness, deflationLagWeight);
    mantleGrainScale = mixDouble(mantleGrainScale, deflationIronLagGrainScale, deflationLagWeight);

    const double evaporiteWeight = std::clamp(thicknessEvaporiteWeight * (0.45 + 0.55 * flatness) * 0.96, 0.0, 0.96);
    if (evaporiteWeight > 1.0e-4) {
        const glm::vec3 saltTarget = glm::mix(aridEvaporitePlayaAlbedoRgb, evaporiteSaltPolygonAlbedoRgb,
                                              static_cast<float>(thicknessEvaporiteWeight));
        const double saltRoughness =
            mixDouble(evaporiteSaltPolygonMinimumRoughness, evaporiteSaltPolygonMaximumRoughness,
                      std::clamp(0.5 + 0.4 * mineralNoiseSample.mineralNoise, 0.0, 1.0));
        mantleAlbedo = glm::mix(mantleAlbedo, saltTarget, static_cast<float>(evaporiteWeight));
        mantleRoughness = mixDouble(mantleRoughness, saltRoughness, evaporiteWeight);
        mantleGrainScale = mixDouble(mantleGrainScale, aridEvaporitePlayaGrainScale, evaporiteWeight);
    }

    glm::vec3 surfaceAlbedo =
        glm::mix(mantleAlbedo, lithology.cliffBedrockAlbedo, static_cast<float>(exposedBedrockStrata));
    double surfaceRoughness = mixDouble(mantleRoughness, lithology.baseBedrockRoughness, exposedBedrockStrata);
    double surfaceGrainScale = mixDouble(mantleGrainScale, lithology.baseBedrockGrainScale, exposedBedrockStrata);

    double coastalBeachWeight = 0.0;
    if (query.hasNearbyWetBasin && query.wetDomainWeight > 1.0e-4 && query.heightAboveWaterlineMeters >= 0.0 &&
        query.heightAboveWaterlineMeters < coastalBeachSandUpperHeightMeters) {
        const double beachElevationFactor =
            1.0 - simulation::math::evaluateSmoothStep(0.5, coastalBeachSandUpperHeightMeters,
                                                       query.heightAboveWaterlineMeters);
        const double beachSlopeFactor = 1.0 - simulation::math::evaluateSmoothStep(0.18, 0.55, effectiveSlope);
        coastalBeachWeight = 0.88 * beachElevationFactor * beachSlopeFactor *
                             std::clamp(query.wetDomainWeight, 0.0, 1.0) * (1.0 - landformShorePlatform);
        surfaceAlbedo = glm::mix(surfaceAlbedo, lithology.waveSortedSandAlbedo, static_cast<float>(coastalBeachWeight));
        surfaceRoughness = mixDouble(surfaceRoughness, lithology.waveSortedSandRoughness, coastalBeachWeight);
        surfaceGrainScale = mixDouble(surfaceGrainScale, lithology.waveSortedSandGrainScale, coastalBeachWeight);
        exposedBedrockStrata *= (1.0 - 0.85 * coastalBeachWeight);
    }

    detail::applyMultiscaleLandformSubaerialOptics(query, lithology.baseBedrockAlbedo, lithology.cliffBedrockAlbedo,
                                                   lithology.baseBedrockGrainScale, lithology.waveSortedSandAlbedo,
                                                   lithology.waveSortedSandRoughness, humidLoamTarget, surfaceAlbedo,
                                                   surfaceRoughness, surfaceGrainScale, exposedBedrockStrata);

    const double borealCanopySnowMaskFraction = detail::applyPedogenicSoilAndVegetationGroundcoverOptics(
        query, effectiveSlope, aridity, evaporiteWeight, coastalBeachWeight, mineralNoiseSample.mineralNoise,
        lithology.mineralTintRgb, surfaceAlbedo, surfaceRoughness, surfaceGrainScale, exposedBedrockStrata);

    double surfaceWetness = 0.0, snowIceCover = 0.0;
    detail::applyRiparianAndTerrestrialCryosphereOptics(
        query, effectiveSlope, flatness, humidFactor, runoffNormalized, precipitationSupply, evaporiteWeight,
        hasActiveRainfall, mineralNoiseSample.snowPatchNoise, mineralNoiseSample.snowPatchVisibility, surfaceAlbedo,
        surfaceRoughness, surfaceGrainScale, exposedBedrockStrata, surfaceWetness, snowIceCover,
        borealCanopySnowMaskFraction);

    output.matteAlbedoRgb = glm::clamp(surfaceAlbedo, glm::vec3{0.015f}, glm::vec3{0.95f});
    output.opticalProperties = sanitizeSurfaceOpticalProperties(
        SurfaceOpticalProperties{
            .roughness = static_cast<float>(surfaceRoughness),
            .wetness = static_cast<float>(surfaceWetness),
            .exposedBedrockStrata = static_cast<float>(exposedBedrockStrata),
            .snowIceCover = static_cast<float>(snowIceCover),
            .mineralGrainScale = static_cast<float>(surfaceGrainScale),
        },
        static_cast<float>(query.surfaceTemperatureKelvin));
    output.blendWeight = static_cast<float>(solidGeologyWeight);
    output.applied = true;
    return output;
}

} // namespace derivean::engine::surfaceExplorer
