#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/schema/GeologicalSurfaceOpticsQuery.hpp"
#include "surface-relief/schema/GeologicalSurfaceOpticsSample.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

[[nodiscard]] inline GeologicalSurfaceOpticsSample evaluateSubmergedGeologicalOptics(
    const GeologicalSurfaceOpticsQuery& query, double effectiveSlope, double solidGeologyWeight,
    const glm::vec3& baseBedrockAlbedo, double baseBedrockRoughness, double baseBedrockGrainScale,
    const glm::vec3& waveSortedSandAlbedo, double waveSortedSandRoughness, double waveSortedSandGrainScale,
    std::uint8_t dominantLithologyFamily = surfaceLithologyFamilyGraniteFelsic) noexcept {
    const auto mixScalar = [](double first, double second, double weight) noexcept -> double {
        return first + weight * (second - first);
    };
    const double waterDepthMeters = std::max(0.0, -query.heightAboveWaterlineMeters);
    const double shallowDepthFactor =
        1.0 - simulation::math::evaluateSmoothStep(2.0, shallowShelfSandMaximumDepthMeters, waterDepthMeters);
    const double gentleSeabedFactor = 1.0 - simulation::math::evaluateSmoothStep(0.25, 0.70, effectiveSlope);
    const double beachSandBoost = std::clamp(static_cast<double>(query.landform.beachSandWeight), 0.0, 1.0);
    const double shorePlatformBoost = std::clamp(static_cast<double>(query.landform.shorePlatformWeight), 0.0, 1.0);
    const double bedrockBoost = std::clamp(static_cast<double>(query.landform.exposedBedrockBoost), 0.0, 1.0);
    const double coastalSandWeight =
        std::max(0.82 * shallowDepthFactor * gentleSeabedFactor * std::clamp(query.wetDomainWeight, 0.0, 1.0),
                 0.90 * beachSandBoost) *
        (1.0 - 0.90 * shorePlatformBoost);
    const double exposedBedrock =
        std::max({simulation::math::evaluateSmoothStep(bedrockExposureSlopeLowerGradient,
                                                       bedrockExposureSlopeUpperGradient, effectiveSlope),
                  0.85 * shorePlatformBoost, 0.85 * bedrockBoost}) *
        (1.0 - 0.80 * coastalSandWeight);
    glm::vec3 seabedAlbedo = glm::mix(baseBedrockAlbedo, waveSortedSandAlbedo, static_cast<float>(coastalSandWeight));
    double seabedRoughness = mixScalar(baseBedrockRoughness, waveSortedSandRoughness, coastalSandWeight);
    double seabedGrainScale = mixScalar(baseBedrockGrainScale, waveSortedSandGrainScale, coastalSandWeight);
    const double biogenicCarbonateMeters =
        std::max(0.0, static_cast<double>(query.process.biogenicCarbonateThicknessMeters));
    if (biogenicCarbonateMeters > 1.0e-4 && waterDepthMeters > 0.0 &&
        waterDepthMeters < submergedReefOpticsCutoffDepthMeters) {
        const double reefThicknessWeight = simulation::math::evaluateSmoothStep(0.2, 8.0, biogenicCarbonateMeters);
        const double shorelineEntryWeight = simulation::math::evaluateSmoothStep(0.0, 1.5, waterDepthMeters);
        const double photicDepthWeight =
            1.0 - simulation::math::evaluateSmoothStep(submergedReefOpticsFullDepthMeters,
                                                       submergedReefOpticsCutoffDepthMeters, waterDepthMeters);
        const double wetDomainGate = std::clamp(query.wetDomainWeight, 0.0, 1.0);
        const double fineSiliciclasticMeters =
            std::max(0.0, static_cast<double>(query.process.fineSiliciclasticThicknessMeters));
        const double mudClearance = std::exp(-std::min(fineSiliciclasticMeters / 25.0, 40.0));
        const double reefSeabedBlend = std::clamp(0.92 * reefThicknessWeight * shorelineEntryWeight *
                                                      photicDepthWeight * wetDomainGate * mudClearance,
                                                  0.0, 0.92);
        seabedAlbedo = glm::mix(seabedAlbedo, biogenicReefCoralSandAlbedoRgb, static_cast<float>(reefSeabedBlend));
        seabedRoughness = mixScalar(seabedRoughness, biogenicReefCoralSandRoughness, reefSeabedBlend);
        seabedGrainScale = mixScalar(seabedGrainScale, biogenicReefCoralSandGrainScale, reefSeabedBlend);
    }
    const glm::vec3 clampedSeabedAlbedo = glm::clamp(seabedAlbedo, glm::vec3{0.015f}, glm::vec3{0.95f});
    return GeologicalSurfaceOpticsSample{
        .matteAlbedoRgb = clampedSeabedAlbedo,
        .opticalProperties = sanitizeSurfaceOpticalProperties(
            SurfaceOpticalProperties{
                .roughness = static_cast<float>(seabedRoughness),
                .wetness = 0.0f,
                .exposedBedrockStrata = static_cast<float>(exposedBedrock),
                .snowIceCover = 0.0f,
                .mineralGrainScale = static_cast<float>(seabedGrainScale),
            },
            static_cast<float>(query.surfaceTemperatureKelvin)),
        .layerStack = sanitizeSurfaceMaterialLayerStack(SurfaceMaterialLayerStack{
            .mineralSubstrateAlbedoRgb = clampedSeabedAlbedo,
            .lithologyFamily = dominantLithologyFamily,
        }),
        .blendWeight = static_cast<float>(solidGeologyWeight),
        .applied = true,
    };
}

struct MultiscaleLandformSubaerialWeights {
    double talusWeight = 0.0;
    double brecciaWeight = 0.0;
    double alluvialWeight = 0.0;
    double sandOverlayWeight = 0.0;
    double seaCliffWeight = 0.0;
    double shorePlatformWeight = 0.0;
};

// Couples multiscale landform surface-exposure weights (talus scree, fracture breccia, alluvial valley floors,
// lithology-matched coastal/dune sand, and rocky wave-cut shore platforms) into geological albedo & micro-optics.
[[nodiscard]] inline MultiscaleLandformSubaerialWeights applyMultiscaleLandformSubaerialOptics(
    const GeologicalSurfaceOpticsQuery& query, const glm::vec3& baseBedrockAlbedo, const glm::vec3& cliffBedrockAlbedo,
    double baseBedrockGrainScale, const glm::vec3& waveSortedSandAlbedo, double waveSortedSandRoughness,
    const glm::vec3& humidLoamTarget, glm::vec3& surfaceAlbedoInOut, glm::vec3& pureMineralAlbedoInOut,
    double& surfaceRoughnessInOut, double& surfaceGrainScaleInOut, double& exposedBedrockStrataInOut) noexcept {
    const MultiscaleLandformEvaluation& landform = query.landform;
    const double talusWeight = std::clamp(static_cast<double>(landform.talusApronWeight), 0.0, 1.0);
    const double brecciaWeight = std::clamp(static_cast<double>(landform.fractureBrecciaWeight), 0.0, 1.0);
    const double alluvialWeight = std::clamp(static_cast<double>(landform.alluvialFloorWeight), 0.0, 1.0);
    const double beachSandWeight = std::clamp(static_cast<double>(landform.beachSandWeight), 0.0, 1.0);
    const double duneSandWeight = std::clamp(static_cast<double>(landform.duneSandWeight), 0.0, 1.0);
    const double shorePlatformWeight = std::clamp(static_cast<double>(landform.shorePlatformWeight), 0.0, 1.0);
    const double seaCliffWeight = std::clamp(static_cast<double>(landform.seaCliffExposureWeight), 0.0, 1.0);

    const auto mixScalar = [](double first, double second, double weight) noexcept -> double {
        return first + weight * (second - first);
    };

    const double rubbleWeight = std::clamp(std::max(talusWeight, 0.85 * brecciaWeight), 0.0, 1.0);
    if (rubbleWeight > 1.0e-4) {
        const glm::vec3 rubbleAlbedo = glm::mix(baseBedrockAlbedo * 0.90f, baseBedrockAlbedo * 1.12f,
                                                static_cast<float>(0.30 + 0.70 * brecciaWeight));
        surfaceAlbedoInOut = glm::mix(surfaceAlbedoInOut, rubbleAlbedo, static_cast<float>(0.45 * rubbleWeight));
        pureMineralAlbedoInOut =
            glm::mix(pureMineralAlbedoInOut, rubbleAlbedo, static_cast<float>(0.45 * rubbleWeight));
        surfaceRoughnessInOut = mixScalar(surfaceRoughnessInOut, 0.88, 0.55 * rubbleWeight);
        surfaceGrainScaleInOut = mixScalar(surfaceGrainScaleInOut, 0.92, rubbleWeight);
        exposedBedrockStrataInOut *= (1.0 - 0.35 * talusWeight);
    }

    if (alluvialWeight > 1.0e-4) {
        const double blend = 0.70 * alluvialWeight;
        surfaceAlbedoInOut = glm::mix(surfaceAlbedoInOut, humidLoamTarget * 0.88f, static_cast<float>(blend));
        surfaceRoughnessInOut = mixScalar(surfaceRoughnessInOut, humidAlluvialLoamRoughness, blend);
        surfaceGrainScaleInOut = mixScalar(surfaceGrainScaleInOut, humidAlluvialLoamGrainScale, blend);
        exposedBedrockStrataInOut *= (1.0 - 0.75 * alluvialWeight);
    }

    const double sandOverlayWeight =
        std::clamp(std::max(0.92 * duneSandWeight, 0.92 * beachSandWeight * (1.0 - shorePlatformWeight)), 0.0, 0.94);
    if (sandOverlayWeight > 1.0e-4) {
        surfaceAlbedoInOut = glm::mix(surfaceAlbedoInOut, waveSortedSandAlbedo, static_cast<float>(sandOverlayWeight));
        pureMineralAlbedoInOut =
            glm::mix(pureMineralAlbedoInOut, waveSortedSandAlbedo, static_cast<float>(sandOverlayWeight));
        surfaceRoughnessInOut = mixScalar(surfaceRoughnessInOut, waveSortedSandRoughness, sandOverlayWeight);
        surfaceGrainScaleInOut = mixScalar(surfaceGrainScaleInOut, 0.08, sandOverlayWeight);
        exposedBedrockStrataInOut *= (1.0 - 0.85 * sandOverlayWeight);
    }

    // Lithology-preserving coastal sea cliffs and wave-cut shore platforms: strip regolith/sand to local bedrock with
    // gentle salt-spray darkening (so carbonate cliffs stay bright chalky white, sandstone stays ochre/red, and basalt
    // stays dark charcoal); swash wet darkening runs once downstream in applyOceanAndSeaIceSurfaceOverlay.
    if (seaCliffWeight > 1.0e-4) {
        const glm::vec3 weatheredCliffTarget = cliffBedrockAlbedo * seaCliffSaltSprayAlbedoMultiplier;
        const double blend = 0.78 * seaCliffWeight;
        surfaceAlbedoInOut = glm::mix(surfaceAlbedoInOut, weatheredCliffTarget, static_cast<float>(blend));
        pureMineralAlbedoInOut = glm::mix(pureMineralAlbedoInOut, weatheredCliffTarget, static_cast<float>(blend));
        surfaceRoughnessInOut = mixScalar(surfaceRoughnessInOut, 0.76, 0.65 * seaCliffWeight);
        surfaceGrainScaleInOut = mixScalar(surfaceGrainScaleInOut, baseBedrockGrainScale, 0.75 * seaCliffWeight);
        exposedBedrockStrataInOut = std::max(exposedBedrockStrataInOut, 0.90 * seaCliffWeight);
    }
    if (shorePlatformWeight > 1.0e-4) {
        const glm::vec3 splashBaseAlbedo = cliffBedrockAlbedo * shorePlatformWetSplashAlbedoMultiplier;
        surfaceAlbedoInOut =
            glm::mix(surfaceAlbedoInOut, splashBaseAlbedo, static_cast<float>(0.88 * shorePlatformWeight));
        pureMineralAlbedoInOut =
            glm::mix(pureMineralAlbedoInOut, splashBaseAlbedo, static_cast<float>(0.88 * shorePlatformWeight));
        surfaceRoughnessInOut = mixScalar(surfaceRoughnessInOut, 0.38, 0.72 * shorePlatformWeight);
        surfaceGrainScaleInOut = mixScalar(surfaceGrainScaleInOut, baseBedrockGrainScale, 0.80 * shorePlatformWeight);
        exposedBedrockStrataInOut = std::max(exposedBedrockStrataInOut, 0.90 * shorePlatformWeight);
    }
    return MultiscaleLandformSubaerialWeights{
        .talusWeight = talusWeight,
        .brecciaWeight = brecciaWeight,
        .alluvialWeight = alluvialWeight,
        .sandOverlayWeight = sandOverlayWeight,
        .seaCliffWeight = seaCliffWeight,
        .shorePlatformWeight = shorePlatformWeight,
    };
}

} // namespace derivean::engine::surfaceExplorer::detail
