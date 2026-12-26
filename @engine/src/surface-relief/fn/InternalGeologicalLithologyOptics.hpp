#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/InternalGeologicalMineralNoise.hpp"
#include "surface-relief/schema/GeologicalSurfaceOpticsQuery.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::surfaceExplorer::detail {

struct GeologicalLithologyBedrockAndSand {
    glm::vec3 mineralTintRgb{1.0f, 1.0f, 1.0f};
    glm::vec3 felsicMantleGraniteAlbedo{0.27f, 0.27f, 0.275f};
    glm::vec3 baseBedrockAlbedo{0.14f, 0.125f, 0.105f};
    glm::vec3 cliffBedrockAlbedo{0.14f, 0.125f, 0.105f};
    double baseBedrockRoughness = 0.78;
    double baseBedrockGrainScale = 0.50;
    glm::vec3 waveSortedSandAlbedo{0.40f, 0.34f, 0.24f};
    double waveSortedSandRoughness = 0.86;
    double waveSortedSandGrainScale = 0.08;
    double sedimentaryCoverWeight = 0.0;
    std::uint8_t dominantLithologyFamily = surfaceLithologyFamilyGraniteFelsic;
};

[[nodiscard]] inline double mixLithologyDouble(double first, double second, double weight) noexcept {
    return first + weight * (second - first);
}

// Evaluates USGS Spectral Library v7 (Kokaly et al. 2017; docs/credits.md) bedrock lithology, volcanic edifices,
// alpine leucogranite, wave-sorted sand, and canyon-wall stratigraphy synchronized 1:1 with sedimentaryBedResistance.
[[nodiscard]] inline GeologicalLithologyBedrockAndSand evaluateGeologicalLithologyBedrockAndSand(
    const GeologicalSurfaceOpticsQuery& query, const BandLimitedMineralNoiseSample& mineralNoiseSample,
    double felsicOpticalWeight, double felsicSedimentFraction, double ironFraction, double humidFactor,
    double aridFactor, double exposedBedrockStrata) noexcept {
    GeologicalLithologyBedrockAndSand output{};
    const auto& process = query.process;
    const double luminanceVariation = 1.0 + 0.16 * mineralNoiseSample.mineralNoise;
    const glm::vec3 mineralTintRgb{
        static_cast<float>(luminanceVariation * (1.0 + 0.065 * mineralNoiseSample.chromaNoise)),
        static_cast<float>(luminanceVariation * (1.0 + 0.010 * mineralNoiseSample.chromaNoise)),
        static_cast<float>(luminanceVariation * (1.0 - 0.075 * mineralNoiseSample.chromaNoise))};
    const float sandToneScale = static_cast<float>(1.0 + 0.08 * mineralNoiseSample.mineralNoise);
    const float graniteWarmth = static_cast<float>(std::clamp(0.5 + 0.5 * mineralNoiseSample.chromaNoise, 0.0, 1.0));
    const float gneissContrast = static_cast<float>(
        std::clamp(0.58 + 0.55 * mineralNoiseSample.mineralNoise - 0.25 * mineralNoiseSample.chromaNoise, 0.0, 1.0));

    const glm::vec3 exposedFelsicGraniteAlbedo =
        glm::mix(darkFracturedGneissAlbedoRgb, coolFelsicGraniteAlbedoRgb, gneissContrast);
    output.mineralTintRgb = mineralTintRgb;
    output.felsicMantleGraniteAlbedo =
        glm::mix(coolFelsicGraniteAlbedoRgb, warmFeldsparGraniteAlbedoRgb, graniteWarmth);
    glm::vec3 crystallineBedrock =
        glm::mix(freshMaficBasaltAlbedoRgb, exposedFelsicGraniteAlbedo, static_cast<float>(felsicOpticalWeight));
    const double cirqueWallWeight = std::clamp(static_cast<double>(query.landform.glacialCirqueWallWeight), 0.0, 1.0);
    if (cirqueWallWeight > 1.0e-4) {
        crystallineBedrock = glm::mix(crystallineBedrock, alpineLeucograniteAlbedoRgb,
                                      static_cast<float>(0.65 * cirqueWallWeight * felsicOpticalWeight));
    }
    glm::vec3 baseBedrockAlbedo = crystallineBedrock * mineralTintRgb;
    if (ironFraction > 1.0e-4) {
        const float ironDarkenWeight = static_cast<float>(std::clamp(ironFraction * 2.5, 0.0, 0.85));
        baseBedrockAlbedo = glm::mix(baseBedrockAlbedo, metallicIronCrustAlbedoRgb, ironDarkenWeight);
    }
    double baseBedrockRoughness =
        mixLithologyDouble(freshMaficBasaltRoughness, felsicGraniteRoughness, felsicOpticalWeight);
    double baseBedrockGrainScale =
        mixLithologyDouble(freshMaficBasaltGrainScale, felsicGraniteGrainScale, felsicOpticalWeight);

    // Authoritative sedimentary rock-cycle provenance (sandstone / shale / limestone-chalk).
    const double coarseMeters = std::max(0.0, static_cast<double>(process.coarseSiliciclasticThicknessMeters));
    const double fineMeters = std::max(0.0, static_cast<double>(process.fineSiliciclasticThicknessMeters));
    const double carbonateMeters = std::max(0.0, static_cast<double>(process.carbonateThicknessMeters));
    const double sedimentaryCoverMeters = coarseMeters + fineMeters + carbonateMeters;
    const double sedimentaryCoverWeight = simulation::math::evaluateSmoothStep(8.0, 95.0, sedimentaryCoverMeters);
    double sandstoneShare = 0.0, shaleShare = 0.0, carbonateShare = 0.0;
    if (sedimentaryCoverMeters > 1.0e-3) {
        const double inverseCover = 1.0 / sedimentaryCoverMeters;
        sandstoneShare = coarseMeters * inverseCover;
        shaleShare = fineMeters * inverseCover;
        carbonateShare = carbonateMeters * inverseCover;
    }

    // GOE-gated continental redbed hematitic oxidation (Rye & Holland 1998, Am. J. Sci. 298): drab anoxic gray-olive
    // sandstones below ~50 Pa O2 transition smoothly to warm hematitic redbeds above ~2000 Pa O2.
    const double oxygenationFactor =
        simulation::math::evaluateSmoothStep(redbedOxygenationLowerPascals, redbedOxygenationUpperPascals,
                                             std::max(0.0, static_cast<double>(process.oxygenPartialPressurePascals)));
    const double basaltFreshness = std::clamp(static_cast<double>(process.basaltFreshness), 0.0, 1.0);
    const double redbedOxidationGate = oxygenationFactor * (1.0 - 0.85 * basaltFreshness);
    const float sandstoneRedbedBlend =
        static_cast<float>(std::clamp(aridFactor * redbedOxidationGate * (0.55 + 0.45 * graniteWarmth), 0.0, 1.0));
    const glm::vec3 baseSandstoneAlbedo =
        glm::mix(anoxicDrabSandstoneAlbedoRgb, buffQuartzSandstoneAlbedoRgb, static_cast<float>(oxygenationFactor));
    const glm::vec3 sandstoneAlbedo = glm::mix(baseSandstoneAlbedo, redbedSandstoneAlbedoRgb, sandstoneRedbedBlend);
    const glm::vec3 oxidizedShaleTarget =
        glm::mix(anoxicAridLateriteDrabAlbedoRgb, aridVariegatedShaleAlbedoRgb, static_cast<float>(oxygenationFactor));
    const glm::vec3 shaleAlbedo =
        glm::mix(humidDarkShaleAlbedoRgb, oxidizedShaleTarget, static_cast<float>(aridFactor));
    const double freshChalkPreference = std::clamp(
        0.10 + 0.90 * std::max(exposedBedrockStrata, static_cast<double>(query.landform.seaCliffExposureWeight)) -
            0.10 * humidFactor * (1.0 - exposedBedrockStrata),
        0.0, 1.0);
    const double biogenicCarbonateMeters = std::max(0.0, static_cast<double>(process.biogenicCarbonateThicknessMeters));
    const double fossilReefWeight = simulation::math::evaluateSmoothStep(2.0, 20.0, biogenicCarbonateMeters);
    const double reefCarbonateShareWeight = simulation::math::evaluateSmoothStep(0.05, 0.35, carbonateShare);
    const double waterDepthMeters = std::max(0.0, -query.heightAboveWaterlineMeters);
    const double fossilCarbonateDepthRetention =
        query.hasNearbyWetBasin
            ? (1.0 - simulation::math::evaluateSmoothStep(submergedReefOpticsFullDepthMeters,
                                                          submergedReefOpticsCutoffDepthMeters, waterDepthMeters))
            : (query.isSubmerged ? 0.0 : 1.0);
    glm::vec3 carbonateAlbedo = glm::mix(weatheredKarstLimestoneAlbedoRgb, paleLimestoneChalkAlbedoRgb,
                                         static_cast<float>(freshChalkPreference));
    if (fossilReefWeight > 1.0e-4 && fossilCarbonateDepthRetention > 1.0e-4) {
        carbonateAlbedo = glm::mix(carbonateAlbedo, fossilReefLimestoneAlbedoRgb,
                                   static_cast<float>(0.85 * fossilReefWeight * fossilCarbonateDepthRetention *
                                                      (0.35 + 0.65 * freshChalkPreference)));
    }

    if (sedimentaryCoverWeight > 1.0e-4) {
        const glm::vec3 meanSedimentaryAlbedo =
            (static_cast<float>(sandstoneShare) * sandstoneAlbedo + static_cast<float>(shaleShare) * shaleAlbedo +
             static_cast<float>(carbonateShare) * carbonateAlbedo) *
            mineralTintRgb;
        const double meanSedimentaryRoughness = sandstoneShare * aridSandstoneOchreRoughness +
                                                shaleShare * sedimentaryShaleRoughness +
                                                carbonateShare * limestoneBedrockRoughness;
        const double meanSedimentaryGrainScale = sandstoneShare * aridSandstoneOchreGrainScale +
                                                 shaleShare * sedimentaryShaleGrainScale +
                                                 carbonateShare * limestoneBedrockGrainScale;
        baseBedrockAlbedo =
            glm::mix(baseBedrockAlbedo, meanSedimentaryAlbedo, static_cast<float>(sedimentaryCoverWeight));
        baseBedrockRoughness =
            mixLithologyDouble(baseBedrockRoughness, meanSedimentaryRoughness, sedimentaryCoverWeight);
        baseBedrockGrainScale =
            mixLithologyDouble(baseBedrockGrainScale, meanSedimentaryGrainScale, sedimentaryCoverWeight);
    }

    // Constructive volcanic edifice scoria & andesitic tuff accents on active volcanic cones/calderas.
    const double volcanicConeWeight = std::clamp(static_cast<double>(query.landform.volcanicConeWeight), 0.0, 1.0);
    const double volcanicCalderaWeight =
        std::clamp(static_cast<double>(query.landform.volcanicCalderaWeight), 0.0, 1.0);
    const double volcanicMask = std::max(volcanicConeWeight, volcanicCalderaWeight);
    double felsicVolcanicShare = felsicOpticalWeight;
    if (volcanicMask > 1.0e-4) {
        const double maficMeters = std::max(0.0, static_cast<double>(process.maficVolcanicEdificeThicknessMeters));
        const double felsicMeters = std::max(0.0, static_cast<double>(process.felsicVolcanicEdificeThicknessMeters));
        felsicVolcanicShare =
            (maficMeters + felsicMeters) > 1.0 ? (felsicMeters / (maficMeters + felsicMeters)) : felsicOpticalWeight;
        const glm::vec3 maficVolcanicAlbedo = glm::mix(
            freshMaficBasaltAlbedoRgb, oxidizedBasaltScoriaAlbedoRgb,
            static_cast<float>(std::clamp(0.35 + 0.50 * volcanicCalderaWeight + 0.25 * graniteWarmth, 0.0, 1.0)));
        const glm::vec3 volcanicTarget =
            glm::mix(maficVolcanicAlbedo, andesiticTuffAlbedoRgb, static_cast<float>(felsicVolcanicShare)) *
            mineralTintRgb;
        const double volcanicBlend = std::clamp(0.75 * volcanicMask, 0.0, 0.85);
        baseBedrockAlbedo = glm::mix(baseBedrockAlbedo, volcanicTarget, static_cast<float>(volcanicBlend));
        baseBedrockRoughness = mixLithologyDouble(baseBedrockRoughness, volcanicScoriaRoughness, 0.65 * volcanicBlend);
        baseBedrockGrainScale =
            mixLithologyDouble(baseBedrockGrainScale, volcanicScoriaGrainScale, 0.65 * volcanicBlend);
    }

    // Wave-sorted coastal/dune sand inherits carbonate coral/shell sand on pale limestone shelves.
    glm::vec3 waveSortedSandAlbedo =
        glm::mix(maficVolcanicBlackSandAlbedoRgb, quartzArkosicSandAlbedoRgb, static_cast<float>(felsicOpticalWeight));
    const double carbonateSandMask = simulation::math::evaluateSmoothStep(0.10, 0.35, carbonateShare);
    if (sedimentaryCoverWeight > 1.0e-4 && carbonateSandMask > 1.0e-4) {
        waveSortedSandAlbedo =
            glm::mix(waveSortedSandAlbedo, paleLimestoneChalkAlbedoRgb * 0.96f,
                     static_cast<float>(0.75 * sedimentaryCoverWeight * carbonateShare * carbonateSandMask));
    }
    const double coralMudClearance = std::exp(-std::min(fineMeters / 25.0, 40.0));
    const double coralSandWeight = simulation::math::evaluateSmoothStep(0.2, 8.0, biogenicCarbonateMeters) *
                                   reefCarbonateShareWeight * coralMudClearance;
    if (coralSandWeight > 1.0e-4) {
        waveSortedSandAlbedo =
            glm::mix(waveSortedSandAlbedo, biogenicReefCoralSandAlbedoRgb, static_cast<float>(0.85 * coralSandWeight));
    }
    waveSortedSandAlbedo *= sandToneScale;

    // Synchronize canyon & escarpment wall strata color banding 1:1 with landform.sedimentaryBedResistance R(z_strat).
    const double canyonWallWeight = std::clamp(static_cast<double>(query.landform.canyonWallExposure), 0.0, 1.0);
    const double landformBedrockBoost = std::clamp(static_cast<double>(query.landform.exposedBedrockBoost), 0.0, 1.0);
    const double bedResistance = std::clamp(static_cast<double>(query.landform.sedimentaryBedResistance), 0.0, 1.0);
    const double capCarbonateFraction =
        (sandstoneShare + carbonateShare) > 1.0e-3 ? (carbonateShare / (sandstoneShare + carbonateShare)) : 0.0;
    const glm::vec3 resistantCaprockAlbedo =
        glm::mix(sandstoneAlbedo, carbonateAlbedo, static_cast<float>(capCarbonateFraction));
    const glm::vec3 strataSyncedAlbedo =
        glm::mix(shaleAlbedo, resistantCaprockAlbedo, static_cast<float>(bedResistance)) * mineralTintRgb;
    const double strataBandShare =
        std::clamp(sedimentaryCoverWeight *
                       std::max({0.92 * canyonWallWeight, 0.72 * exposedBedrockStrata, 0.55 * landformBedrockBoost}),
                   0.0, 0.95);
    const glm::vec3 sedimentaryCliffAlbedo =
        glm::mix(baseBedrockAlbedo, strataSyncedAlbedo, static_cast<float>(strataBandShare));

    const double strataBand = 0.5 + 0.5 * std::sin(query.localElevationMeters * (2.0 * std::numbers::pi / 55.0) +
                                                   1.4 * mineralNoiseSample.mineralNoise);
    const glm::vec3 aridOchreStrataTarget =
        glm::mix(anoxicAridLateriteDrabAlbedoRgb, aridSandstoneOchreAlbedoRgb, static_cast<float>(oxygenationFactor));
    const glm::vec3 aridCanyonStrataAlbedo =
        glm::mix(aridOchreStrataTarget, aridLimestoneBuffStrataAlbedoRgb, static_cast<float>(0.38 * strataBand)) *
        mineralTintRgb;
    const double aridCliffOchreShare =
        std::clamp(aridFactor * felsicSedimentFraction * std::max(0.88 * canyonWallWeight, 0.52 * landformBedrockBoost),
                   0.0, 0.92);
    const glm::vec3 aridCliffFallback =
        glm::mix(baseBedrockAlbedo, aridCanyonStrataAlbedo, static_cast<float>(aridCliffOchreShare));
    glm::vec3 cliffBedrockAlbedo =
        glm::mix(aridCliffFallback, sedimentaryCliffAlbedo, static_cast<float>(sedimentaryCoverWeight));
    const double subaerialFossilCliffGate =
        query.hasNearbyWetBasin ? simulation::math::evaluateSmoothStep(0.0, 2.5, query.heightAboveWaterlineMeters)
                                : (query.isSubmerged ? 0.0 : 1.0);
    if (fossilReefWeight > 1.0e-4 && reefCarbonateShareWeight > 1.0e-4 && subaerialFossilCliffGate > 1.0e-4) {
        const double cliffExposureGate =
            std::clamp(std::max({exposedBedrockStrata, canyonWallWeight,
                                 static_cast<double>(query.landform.seaCliffExposureWeight), landformBedrockBoost}),
                       0.0, 1.0);
        const double fossilCliffBlend = std::clamp(0.85 * fossilReefWeight * reefCarbonateShareWeight *
                                                       subaerialFossilCliffGate * (0.25 + 0.75 * cliffExposureGate),
                                                   0.0, 0.85);
        cliffBedrockAlbedo = glm::mix(cliffBedrockAlbedo, fossilReefLimestoneAlbedoRgb * mineralTintRgb,
                                      static_cast<float>(fossilCliffBlend));
    }

    output.baseBedrockAlbedo = baseBedrockAlbedo;
    output.cliffBedrockAlbedo = cliffBedrockAlbedo;
    output.baseBedrockRoughness = baseBedrockRoughness;
    output.baseBedrockGrainScale = baseBedrockGrainScale;
    output.waveSortedSandAlbedo = waveSortedSandAlbedo;
    output.waveSortedSandRoughness =
        mixLithologyDouble(maficVolcanicBlackSandRoughness, quartzArkosicSandRoughness, felsicOpticalWeight);
    output.waveSortedSandGrainScale =
        mixLithologyDouble(maficVolcanicBlackSandGrainScale, quartzArkosicSandGrainScale, felsicOpticalWeight);
    output.sedimentaryCoverWeight = sedimentaryCoverWeight;
    output.dominantLithologyFamily = classifyDominantLithologyFamily(
        felsicOpticalWeight, sedimentaryCoverWeight, sandstoneShare, shaleShare, carbonateShare, 0.0, volcanicMask,
        felsicVolcanicShare, bedResistance, canyonWallWeight > 0.25 || exposedBedrockStrata > 0.50);
    return output;
}

} // namespace derivean::engine::surfaceExplorer::detail
