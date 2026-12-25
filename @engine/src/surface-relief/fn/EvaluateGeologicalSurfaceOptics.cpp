#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/InternalGeologicalCryosphereOptics.hpp"
#include "surface-relief/fn/InternalGeologicalLandformOptics.hpp"
#include "surface-relief/fn/InternalGeologicalMineralNoise.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <numbers>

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
    // Nonlinear mafic absorption dominance keeps mixed basalt-rich rock genuinely dark volcanic while felsic-rich
    // provinces expose bright granite, sandstone, and quartz sand (USGS Spectral Library v7, Kokaly et al. 2017).
    const double felsicOpticalWeight = std::pow(felsicFraction, 1.35);
    const double felsicSedimentFraction = simulation::math::evaluateSmoothStep(0.15, 0.70, felsicFraction);
    const double ironFraction = std::clamp(static_cast<double>(process.surfaceIronMassFraction), 0.0, 1.0);

    const detail::BandLimitedMineralNoiseSample mineralNoiseSample = detail::evaluateBandLimitedMineralNoise(query);
    const double luminanceVariation = 1.0 + 0.16 * mineralNoiseSample.mineralNoise;
    const glm::vec3 mineralTintRgb{
        static_cast<float>(luminanceVariation * (1.0 + 0.065 * mineralNoiseSample.chromaNoise)),
        static_cast<float>(luminanceVariation * (1.0 + 0.010 * mineralNoiseSample.chromaNoise)),
        static_cast<float>(luminanceVariation * (1.0 - 0.075 * mineralNoiseSample.chromaNoise)),
    };
    const float sandToneScale = static_cast<float>(1.0 + 0.08 * mineralNoiseSample.mineralNoise);
    const float graniteWarmth = static_cast<float>(std::clamp(0.5 + 0.5 * mineralNoiseSample.chromaNoise, 0.0, 1.0));
    const float gneissContrast = static_cast<float>(
        std::clamp(0.58 + 0.55 * mineralNoiseSample.mineralNoise - 0.25 * mineralNoiseSample.chromaNoise, 0.0, 1.0));

    const glm::vec3 exposedFelsicGraniteAlbedo =
        glm::mix(darkFracturedGneissAlbedoRgb, coolFelsicGraniteAlbedoRgb, gneissContrast);
    const glm::vec3 felsicMantleGraniteAlbedo =
        glm::mix(coolFelsicGraniteAlbedoRgb, warmFeldsparGraniteAlbedoRgb, graniteWarmth);
    glm::vec3 baseBedrockAlbedo =
        glm::mix(freshMaficBasaltAlbedoRgb, exposedFelsicGraniteAlbedo, static_cast<float>(felsicOpticalWeight)) *
        mineralTintRgb;
    if (ironFraction > 1.0e-4) {
        const float ironDarkenWeight = static_cast<float>(std::clamp(ironFraction * 2.5, 0.0, 0.85));
        baseBedrockAlbedo = glm::mix(baseBedrockAlbedo, metallicIronCrustAlbedoRgb, ironDarkenWeight);
    }
    const double baseBedrockRoughness =
        mixDouble(freshMaficBasaltRoughness, felsicGraniteRoughness, felsicOpticalWeight);
    const double baseBedrockGrainScale =
        mixDouble(freshMaficBasaltGrainScale, felsicGraniteGrainScale, felsicOpticalWeight);

    const glm::vec3 waveSortedSandAlbedo =
        glm::mix(maficVolcanicBlackSandAlbedoRgb, quartzArkosicSandAlbedoRgb, static_cast<float>(felsicOpticalWeight)) *
        sandToneScale;
    const double waveSortedSandRoughness =
        mixDouble(maficVolcanicBlackSandRoughness, quartzArkosicSandRoughness, felsicOpticalWeight);
    const double waveSortedSandGrainScale =
        mixDouble(maficVolcanicBlackSandGrainScale, quartzArkosicSandGrainScale, felsicOpticalWeight);

    if (query.isSubmerged) {
        return detail::evaluateSubmergedGeologicalOptics(
            query, effectiveSlope, solidGeologyWeight, baseBedrockAlbedo, baseBedrockRoughness, baseBedrockGrainScale,
            waveSortedSandAlbedo, waveSortedSandRoughness, waveSortedSandGrainScale);
    }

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
    const double evaporiteIndex = (query.hasAtmosphere && query.hasSurfaceHydrosphere)
                                      ? std::clamp(static_cast<double>(process.closedBasinEvaporiteIndex), 0.0, 1.0)
                                      : 0.0;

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
    const double burialSuppression =
        flatness *
        std::clamp(0.85 * sandPotential + 0.90 * evaporiteIndex + 0.45 * humidFactor * runoffNormalized, 0.0, 0.92);
    const double landformBedrockBoost = std::clamp(static_cast<double>(query.landform.exposedBedrockBoost), 0.0, 1.0);
    const double landformYardangScour = std::clamp(static_cast<double>(query.landform.yardangScourWeight), 0.0, 1.0);
    const double landformShorePlatform = std::clamp(static_cast<double>(query.landform.shorePlatformWeight), 0.0, 1.0);
    double exposedBedrockStrata =
        std::clamp(std::max({rawBedrockExposure * (1.0 - burialSuppression), landformBedrockBoost,
                             0.85 * landformShorePlatform, 0.80 * landformYardangScour}),
                   0.0, 1.0);

    const double basaltFreshness = std::clamp(static_cast<double>(process.basaltFreshness), 0.0, 1.0);
    const double weatheringIntensity =
        (query.hasAtmosphere ? std::clamp(0.40 + 0.45 * humidFactor + 0.35 * aridFactor, 0.0, 0.90) : 0.25) *
        (1.0 - 0.85 * basaltFreshness);
    const glm::vec3 maficMantleAlbedo =
        glm::mix(freshMaficBasaltAlbedoRgb, weatheredMaficRegolithAlbedoRgb, static_cast<float>(weatheringIntensity));
    glm::vec3 mantleAlbedo =
        glm::mix(maficMantleAlbedo, felsicMantleGraniteAlbedo, static_cast<float>(felsicOpticalWeight)) *
        mineralTintRgb;
    double mantleRoughness =
        mixDouble(mixDouble(freshMaficBasaltRoughness, weatheredMaficRegolithRoughness, weatheringIntensity),
                  felsicGraniteRoughness, felsicOpticalWeight);
    double mantleGrainScale =
        mixDouble(mixDouble(freshMaficBasaltGrainScale, weatheredMaficRegolithGrainScale, weatheringIntensity),
                  felsicGraniteGrainScale, felsicOpticalWeight);

    const double aridOchreWeight = aridFactor * felsicSedimentFraction * flatness * 0.78;
    mantleAlbedo =
        glm::mix(mantleAlbedo, aridSandstoneOchreAlbedoRgb * mineralTintRgb, static_cast<float>(aridOchreWeight));
    mantleRoughness = mixDouble(mantleRoughness, aridSandstoneOchreRoughness, aridOchreWeight);
    mantleGrainScale = mixDouble(mantleGrainScale, aridSandstoneOchreGrainScale, aridOchreWeight);

    const double humidClayWeight = humidFactor * (0.45 + 0.55 * runoffNormalized) * (0.35 + 0.65 * flatness) * 0.72;
    const glm::vec3 humidLoamTarget = glm::mix(weatheredMaficRegolithAlbedoRgb * 0.90f, humidAlluvialLoamAlbedoRgb,
                                               static_cast<float>(0.35 + 0.65 * felsicOpticalWeight)) *
                                      mineralTintRgb;
    mantleAlbedo = glm::mix(mantleAlbedo, humidLoamTarget, static_cast<float>(humidClayWeight));
    mantleRoughness = mixDouble(mantleRoughness, humidAlluvialLoamRoughness, humidClayWeight);
    mantleGrainScale = mixDouble(mantleGrainScale, humidAlluvialLoamGrainScale, humidClayWeight);

    const double aeolianSandWeight =
        sandPotential * (1.0 - simulation::math::evaluateSmoothStep(0.25, 0.65, effectiveSlope)) * 0.90;
    mantleAlbedo = glm::mix(mantleAlbedo, waveSortedSandAlbedo, static_cast<float>(aeolianSandWeight));
    mantleRoughness = mixDouble(mantleRoughness, waveSortedSandRoughness, aeolianSandWeight);
    mantleGrainScale = mixDouble(mantleGrainScale, waveSortedSandGrainScale, aeolianSandWeight);

    const double deflationLagWeight =
        std::clamp(0.75 * deflationPotential + 0.55 * ironFraction * (0.35 + 0.65 * deflationPotential), 0.0, 0.85) *
        (1.0 - 0.85 * aeolianSandWeight);
    mantleAlbedo =
        glm::mix(mantleAlbedo, deflationIronLagAlbedoRgb * mineralTintRgb, static_cast<float>(deflationLagWeight));
    mantleRoughness = mixDouble(mantleRoughness, deflationIronLagRoughness, deflationLagWeight);
    mantleGrainScale = mixDouble(mantleGrainScale, deflationIronLagGrainScale, deflationLagWeight);

    const double evaporiteWeight = std::clamp(evaporiteIndex * flatness * 0.96, 0.0, 0.96);
    mantleAlbedo = glm::mix(mantleAlbedo, aridEvaporitePlayaAlbedoRgb, static_cast<float>(evaporiteWeight));
    mantleRoughness = mixDouble(mantleRoughness, aridEvaporitePlayaRoughness, evaporiteWeight);
    mantleGrainScale = mixDouble(mantleGrainScale, aridEvaporitePlayaGrainScale, evaporiteWeight);

    const double canyonWallWeight = std::clamp(static_cast<double>(query.landform.canyonWallExposure), 0.0, 1.0);
    const double strataBand = 0.5 + 0.5 * std::sin(query.localElevationMeters * (2.0 * std::numbers::pi / 55.0) +
                                                   1.4 * mineralNoiseSample.mineralNoise);
    const glm::vec3 aridCanyonStrataAlbedo =
        glm::mix(aridSandstoneOchreAlbedoRgb, aridLimestoneBuffStrataAlbedoRgb, static_cast<float>(0.38 * strataBand)) *
        mineralTintRgb;
    const double aridCliffOchreShare =
        std::clamp(aridFactor * felsicSedimentFraction * std::max(0.88 * canyonWallWeight, 0.52 * landformBedrockBoost),
                   0.0, 0.92);
    const glm::vec3 cliffBedrockAlbedo =
        glm::mix(baseBedrockAlbedo, aridCanyonStrataAlbedo, static_cast<float>(aridCliffOchreShare));
    glm::vec3 surfaceAlbedo = glm::mix(mantleAlbedo, cliffBedrockAlbedo, static_cast<float>(exposedBedrockStrata));
    double surfaceRoughness = mixDouble(mantleRoughness, baseBedrockRoughness, exposedBedrockStrata);
    double surfaceGrainScale = mixDouble(mantleGrainScale, baseBedrockGrainScale, exposedBedrockStrata);

    if (query.hasNearbyWetBasin && query.wetDomainWeight > 1.0e-4 && query.heightAboveWaterlineMeters >= 0.0 &&
        query.heightAboveWaterlineMeters < coastalBeachSandUpperHeightMeters) {
        const double beachElevationFactor =
            1.0 - simulation::math::evaluateSmoothStep(0.5, coastalBeachSandUpperHeightMeters,
                                                       query.heightAboveWaterlineMeters);
        const double beachSlopeFactor = 1.0 - simulation::math::evaluateSmoothStep(0.18, 0.55, effectiveSlope);
        const double coastalBeachWeight = 0.88 * beachElevationFactor * beachSlopeFactor *
                                          std::clamp(query.wetDomainWeight, 0.0, 1.0) * (1.0 - landformShorePlatform);
        surfaceAlbedo = glm::mix(surfaceAlbedo, waveSortedSandAlbedo, static_cast<float>(coastalBeachWeight));
        surfaceRoughness = mixDouble(surfaceRoughness, waveSortedSandRoughness, coastalBeachWeight);
        surfaceGrainScale = mixDouble(surfaceGrainScale, waveSortedSandGrainScale, coastalBeachWeight);
        exposedBedrockStrata *= (1.0 - 0.85 * coastalBeachWeight);
    }

    detail::applyMultiscaleLandformSubaerialOptics(
        query, baseBedrockAlbedo, baseBedrockGrainScale, waveSortedSandAlbedo, waveSortedSandRoughness, humidLoamTarget,
        surfaceAlbedo, surfaceRoughness, surfaceGrainScale, exposedBedrockStrata);

    double surfaceWetness = 0.0;
    double snowIceCover = 0.0;
    detail::applyRiparianAndTerrestrialCryosphereOptics(
        query, effectiveSlope, flatness, humidFactor, runoffNormalized, precipitationSupply, evaporiteWeight,
        hasActiveRainfall, mineralNoiseSample.snowPatchNoise, mineralNoiseSample.snowPatchVisibility, surfaceAlbedo,
        surfaceRoughness, surfaceGrainScale, exposedBedrockStrata, surfaceWetness, snowIceCover);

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
