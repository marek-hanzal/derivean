#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/InternalGeologicalLithologyOptics.hpp"
#include "surface-relief/fn/InternalGeologicalMineralNoise.hpp"
#include "surface-relief/schema/GeologicalSurfaceOpticsQuery.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

struct SubaerialMantleOpticsEvaluation {
    glm::vec3 surfaceAlbedo{0.18f, 0.16f, 0.14f};
    glm::vec3 pureMineralSurfaceAlbedo{0.18f, 0.16f, 0.14f};
    glm::vec3 humidLoamTarget{0.175f, 0.148f, 0.115f};
    double surfaceRoughness = 0.78;
    double surfaceGrainScale = 0.40;
    double aridOchreWeight = 0.0;
    double humidClayWeight = 0.0;
    double moraineWeight = 0.0;
    double aeolianSandWeight = 0.0;
    double deflationLagWeight = 0.0;
    double evaporiteWeight = 0.0;
    double coastalBeachWeight = 0.0;
};

[[nodiscard]] inline SubaerialMantleOpticsEvaluation evaluateSubaerialMantleAndBeachOptics(
    const GeologicalSurfaceOpticsQuery& query, const GeologicalLithologyBedrockAndSand& lithology,
    const BandLimitedMineralNoiseSample& mineralNoiseSample, double effectiveSlope, double flatness,
    double felsicOpticalWeight, double felsicSedimentFraction, double ironFraction, double humidFactor,
    double aridFactor, double runoffNormalized, double sandPotential, double deflationPotential,
    double thicknessEvaporiteWeight, double landformShorePlatform, double& exposedBedrockStrataInOut) noexcept {
    const auto mixScalar = [](double first, double second, double weight) noexcept -> double {
        return first + weight * (second - first);
    };
    const SurfaceProcessPointSample& process = query.process;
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
        mixScalar(mixScalar(freshMaficBasaltRoughness, weatheredMaficRegolithRoughness, weatheringIntensity),
                  felsicGraniteRoughness, felsicOpticalWeight);
    double mantleGrainScale =
        mixScalar(mixScalar(freshMaficBasaltGrainScale, weatheredMaficRegolithGrainScale, weatheringIntensity),
                  felsicGraniteGrainScale, felsicOpticalWeight);
    if (lithology.sedimentaryCoverWeight > 1.0e-4) {
        const double mantleSedimentBlend = 0.68 * lithology.sedimentaryCoverWeight;
        mantleAlbedo = glm::mix(mantleAlbedo, lithology.baseBedrockAlbedo, static_cast<float>(mantleSedimentBlend));
        mantleRoughness = mixScalar(mantleRoughness, lithology.baseBedrockRoughness, mantleSedimentBlend);
        mantleGrainScale = mixScalar(mantleGrainScale, lithology.baseBedrockGrainScale, mantleSedimentBlend);
    }
    glm::vec3 pureMineralMantleAlbedo = mantleAlbedo;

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
    mantleRoughness = mixScalar(mantleRoughness, aridSandstoneOchreRoughness, aridOchreWeight);
    mantleGrainScale = mixScalar(mantleGrainScale, aridSandstoneOchreGrainScale, aridOchreWeight);

    const double humidClayWeight = humidFactor * (0.45 + 0.55 * runoffNormalized) * (0.35 + 0.65 * flatness) * 0.72;
    const glm::vec3 humidLoamTarget = glm::mix(weatheredMaficRegolithAlbedoRgb * 0.90f, humidAlluvialLoamAlbedoRgb,
                                               static_cast<float>(0.35 + 0.65 * felsicOpticalWeight)) *
                                      lithology.mineralTintRgb;
    mantleAlbedo = glm::mix(mantleAlbedo, humidLoamTarget, static_cast<float>(humidClayWeight));
    mantleRoughness = mixScalar(mantleRoughness, humidAlluvialLoamRoughness, humidClayWeight);
    mantleGrainScale = mixScalar(mantleGrainScale, humidAlluvialLoamGrainScale, humidClayWeight);

    const double moraineWeight = std::clamp(static_cast<double>(query.landform.glacialMoraineWeight), 0.0, 1.0);
    if (moraineWeight > 1.0e-4) {
        const double moraineBlend = 0.78 * moraineWeight;
        mantleAlbedo = glm::mix(mantleAlbedo, glacialMoraineFlourAlbedoRgb * lithology.mineralTintRgb,
                                static_cast<float>(moraineBlend));
        mantleRoughness = mixScalar(mantleRoughness, glacialMoraineRoughness, moraineBlend);
        mantleGrainScale = mixScalar(mantleGrainScale, glacialMoraineGrainScale, moraineBlend);
    }

    const double aeolianSandWeight =
        sandPotential * (1.0 - simulation::math::evaluateSmoothStep(0.25, 0.65, effectiveSlope)) * 0.90;
    mantleAlbedo = glm::mix(mantleAlbedo, lithology.waveSortedSandAlbedo, static_cast<float>(aeolianSandWeight));
    pureMineralMantleAlbedo =
        glm::mix(pureMineralMantleAlbedo, lithology.waveSortedSandAlbedo, static_cast<float>(aeolianSandWeight));
    mantleRoughness = mixScalar(mantleRoughness, lithology.waveSortedSandRoughness, aeolianSandWeight);
    mantleGrainScale = mixScalar(mantleGrainScale, lithology.waveSortedSandGrainScale, aeolianSandWeight);

    const double deflationLagWeight =
        std::clamp(0.75 * deflationPotential + 0.55 * ironFraction * (0.35 + 0.65 * deflationPotential), 0.0, 0.85) *
        (1.0 - 0.85 * aeolianSandWeight);
    const glm::vec3 deflationLagAlbedo = deflationIronLagAlbedoRgb * lithology.mineralTintRgb;
    mantleAlbedo = glm::mix(mantleAlbedo, deflationLagAlbedo, static_cast<float>(deflationLagWeight));
    pureMineralMantleAlbedo =
        glm::mix(pureMineralMantleAlbedo, deflationLagAlbedo, static_cast<float>(deflationLagWeight));
    mantleRoughness = mixScalar(mantleRoughness, deflationIronLagRoughness, deflationLagWeight);
    mantleGrainScale = mixScalar(mantleGrainScale, deflationIronLagGrainScale, deflationLagWeight);

    const double evaporiteWeight = std::clamp(thicknessEvaporiteWeight * (0.45 + 0.55 * flatness) * 0.96, 0.0, 0.96);
    if (evaporiteWeight > 1.0e-4) {
        const glm::vec3 saltTarget = glm::mix(aridEvaporitePlayaAlbedoRgb, evaporiteSaltPolygonAlbedoRgb,
                                              static_cast<float>(thicknessEvaporiteWeight));
        const double saltRoughness =
            mixScalar(evaporiteSaltPolygonMinimumRoughness, evaporiteSaltPolygonMaximumRoughness,
                      std::clamp(0.5 + 0.4 * mineralNoiseSample.mineralNoise, 0.0, 1.0));
        mantleAlbedo = glm::mix(mantleAlbedo, saltTarget, static_cast<float>(evaporiteWeight));
        pureMineralMantleAlbedo = glm::mix(pureMineralMantleAlbedo, saltTarget, static_cast<float>(evaporiteWeight));
        mantleRoughness = mixScalar(mantleRoughness, saltRoughness, evaporiteWeight);
        mantleGrainScale = mixScalar(mantleGrainScale, aridEvaporitePlayaGrainScale, evaporiteWeight);
    }

    glm::vec3 surfaceAlbedo =
        glm::mix(mantleAlbedo, lithology.cliffBedrockAlbedo, static_cast<float>(exposedBedrockStrataInOut));
    glm::vec3 pureMineralSurfaceAlbedo =
        glm::mix(pureMineralMantleAlbedo, lithology.cliffBedrockAlbedo, static_cast<float>(exposedBedrockStrataInOut));
    double surfaceRoughness = mixScalar(mantleRoughness, lithology.baseBedrockRoughness, exposedBedrockStrataInOut);
    double surfaceGrainScale = mixScalar(mantleGrainScale, lithology.baseBedrockGrainScale, exposedBedrockStrataInOut);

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
        pureMineralSurfaceAlbedo =
            glm::mix(pureMineralSurfaceAlbedo, lithology.waveSortedSandAlbedo, static_cast<float>(coastalBeachWeight));
        surfaceRoughness = mixScalar(surfaceRoughness, lithology.waveSortedSandRoughness, coastalBeachWeight);
        surfaceGrainScale = mixScalar(surfaceGrainScale, lithology.waveSortedSandGrainScale, coastalBeachWeight);
        exposedBedrockStrataInOut *= (1.0 - 0.85 * coastalBeachWeight);
    }

    return SubaerialMantleOpticsEvaluation{
        .surfaceAlbedo = surfaceAlbedo,
        .pureMineralSurfaceAlbedo = pureMineralSurfaceAlbedo,
        .humidLoamTarget = humidLoamTarget,
        .surfaceRoughness = surfaceRoughness,
        .surfaceGrainScale = surfaceGrainScale,
        .aridOchreWeight = aridOchreWeight,
        .humidClayWeight = humidClayWeight,
        .moraineWeight = moraineWeight,
        .aeolianSandWeight = aeolianSandWeight,
        .deflationLagWeight = deflationLagWeight,
        .evaporiteWeight = evaporiteWeight,
        .coastalBeachWeight = coastalBeachWeight,
    };
}

} // namespace derivean::engine::surfaceExplorer::detail
