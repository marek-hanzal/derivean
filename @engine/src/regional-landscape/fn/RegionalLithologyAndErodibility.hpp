#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalStructuralFields.hpp"
#include "regional-landscape/schema/RegionalSolverWorkspace.hpp"
#include "surface-relief/fn/InternalSedimentaryStratigraphyProfile.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::regionalLandscape {

struct RegionalBaseLithologyProperties {
    float baseRockErodibilityPerYear = 0.0f;
    float baseBedrockResistance = 0.5f;
    float sedimentaryStratigraphyWeight = 0.0f;
    float stratigraphyCompositionBias = 0.0f;
    float criticalSlopeGradient = 1.0f;
    float hillslopeDiffusivitySquareMetersPerYear = 0.005f;
    float soilMantleWeight = 0.0f;
};

struct RegionalDynamicRockProperties {
    float erodibilityPerYear = 0.0f;
    float bedrockResistance = 0.5f;
};

namespace detail {

[[nodiscard]] inline double evaluateScalarStratigraphicWave(double stratigraphicElevationMeters,
                                                            double wavelengthMeters, std::uint64_t seed) noexcept {
    const double scaled = stratigraphicElevationMeters / wavelengthMeters;
    const double layerFloor = std::floor(scaled);
    const double localFraction = scaled - layerFloor;
    const auto baseLayer = static_cast<std::int64_t>(layerFloor);
    const double lowerValue = surfaceExplorer::detail::stratigraphy::hashStratigraphicLayerValue(baseLayer, seed);
    const double upperValue = surfaceExplorer::detail::stratigraphy::hashStratigraphicLayerValue(baseLayer + 1, seed);
    const double fade =
        localFraction * localFraction * localFraction * (localFraction * (localFraction * 6.0 - 15.0) + 10.0);
    return lowerValue + fade * (upperValue - lowerValue);
}

} // namespace detail

// Derives base rock erodibility, bedrock competence, hillslope critical slope, and biotic creep diffusivity directly
// from authoritative L6 lithology, lithification, soil mantle, and living vegetation biomass (Istanbulluoglu & Bras
// 2005; Gabet et al. 2003; Roering et al. 1999; docs/credits.md).
[[nodiscard]] inline RegionalBaseLithologyProperties evaluateRegionalBaseLithology(
    const surfaceExplorer::SurfaceProcessPointSample& processSample) noexcept {
    const double coarseMeters = std::max<double>(0.0, processSample.coarseSiliciclasticThicknessMeters);
    const double fineMeters = std::max<double>(0.0, processSample.fineSiliciclasticThicknessMeters);
    const double carbonateMeters = std::max<double>(0.0, processSample.carbonateThicknessMeters);
    const double evaporiteMeters = std::max<double>(0.0, processSample.evaporiteThicknessMeters);
    const double sedimentaryCoverMeters = coarseMeters + fineMeters + carbonateMeters + evaporiteMeters;
    const double lithification = std::clamp<double>(processSample.sedimentLithificationFraction, 0.0, 1.0);
    const double felsicFraction = std::clamp<double>(processSample.felsicSilicateFraction, 0.0, 1.0);
    const double basaltFreshness = std::clamp<double>(processSample.basaltFreshness, 0.0, 1.0);

    // Crystalline basement competence: felsic granite/gneiss and fresh mafic basalt resist incision.
    const double basaltErodibilityScale = 0.72 - 0.22 * basaltFreshness;
    const double crystallineErodibilityScale = basaltErodibilityScale * (1.0 - felsicFraction) + 0.44 * felsicFraction;
    const double crystallineResistance =
        (0.62 + 0.18 * basaltFreshness) * (1.0 - felsicFraction) + 0.84 * felsicFraction;

    double sedimentaryErodibilityScale = crystallineErodibilityScale;
    double sedimentaryResistance = crystallineResistance;
    double sandstoneShare = 0.0;
    double shaleShare = 0.0;
    double carbonateShare = 0.0;
    if (sedimentaryCoverMeters > 1.0e-3) {
        const double inverseCover = 1.0 / sedimentaryCoverMeters;
        sandstoneShare = coarseMeters * inverseCover;
        shaleShare = fineMeters * inverseCover;
        carbonateShare = carbonateMeters * inverseCover;
        const double evaporiteShare = evaporiteMeters * inverseCover;
        const double lithifiedScale = 1.45 - 0.60 * lithification;
        sedimentaryErodibilityScale = lithifiedScale * (0.85 * sandstoneShare + 1.85 * shaleShare +
                                                        0.90 * carbonateShare + 2.40 * evaporiteShare);
        sedimentaryResistance =
            std::clamp((0.28 + 0.42 * lithification) *
                           (0.76 * sandstoneShare + 0.24 * shaleShare + 0.72 * carbonateShare + 0.12 * evaporiteShare),
                       0.12, 0.88);
    }

    const double coverWeight = detail::regionalSmoothStep(15.0, 180.0, sedimentaryCoverMeters);
    const double strataCoverWeight =
        detail::regionalSmoothStep(25.0, 220.0, coarseMeters + fineMeters + carbonateMeters);
    const double combinedErodibilityScale =
        crystallineErodibilityScale * (1.0 - coverWeight) + sedimentaryErodibilityScale * coverWeight;
    const double combinedResistance = crystallineResistance * (1.0 - coverWeight) + sedimentaryResistance * coverWeight;

    const double vegetationCover = detail::regionalSmoothStep(
        0.15, 6.0, std::max<double>(0.0, processSample.vegetationBiomassKilogramsPerSquareMeter));
    const double soilMantleWeight =
        detail::regionalSmoothStep(0.08, 0.65, std::max<double>(0.0, processSample.soilThicknessMeters));
    const double softMantleBlend = std::clamp(std::max(soilMantleWeight, 0.75 * vegetationCover), 0.0, 1.0);
    const double vegetationErodibilityFactor = 1.0 - maximumVegetationErodibilityReduction * vegetationCover;
    const double criticalSlope = bedrockCriticalHillslopeGradient +
                                 (soilCriticalHillslopeGradient - bedrockCriticalHillslopeGradient) * softMantleBlend;
    const double diffusivity = bedrockBaseDiffusivitySquareMetersPerYear +
                               (soilBioticDiffusivitySquareMetersPerYear - bedrockBaseDiffusivitySquareMetersPerYear) *
                                   std::clamp(0.45 * soilMantleWeight + 0.55 * vegetationCover, 0.0, 1.0);

    return RegionalBaseLithologyProperties{
        .baseRockErodibilityPerYear = static_cast<float>(referenceBedrockErodibilityPerYear * combinedErodibilityScale *
                                                         vegetationErodibilityFactor),
        .baseBedrockResistance = static_cast<float>(std::clamp(combinedResistance, 0.08, 0.95)),
        .sedimentaryStratigraphyWeight = static_cast<float>(strataCoverWeight * (0.25 + 0.75 * lithification)),
        .stratigraphyCompositionBias = static_cast<float>(0.22 * (sandstoneShare + 0.90 * carbonateShare - shaleShare)),
        .criticalSlopeGradient = static_cast<float>(criticalSlope),
        .hillslopeDiffusivitySquareMetersPerYear = static_cast<float>(diffusivity),
        .soilMantleWeight = static_cast<float>(softMantleBlend),
    };
}

// Fast per-step 3D differential erodibility K(x, y, z) synchronized 1:1 with optical sedimentary bed resistance.
[[nodiscard]] inline RegionalDynamicRockProperties evaluateRegionalDynamicErodibilityAndResistance(
    const RegionalNodePhysicalInputs& inputs, float currentElevationMeters, float alluviumDepthMeters,
    std::uint64_t planetSeed) noexcept {
    double bedrockResistance = static_cast<double>(inputs.baseBedrockResistance);
    double strataErodibilityScale = 1.0;
    if (inputs.sedimentaryStratigraphyWeight > 1.0e-4f) {
        using namespace surfaceExplorer::stratigraphy;
        const std::uint64_t effectiveSeed = planetSeed != 0U ? planetSeed : defaultRegionalLandscapeSeed;
        const double stratigraphicElevation =
            static_cast<double>(currentElevationMeters) + static_cast<double>(inputs.stratigraphicTiltOffsetMeters);
        const double supergroupWave =
            detail::evaluateScalarStratigraphicWave(stratigraphicElevation, supergroupStratigraphyWavelengthMeters,
                                                    effectiveSeed ^ stratigraphySupergroupSeedSalt);
        const double majorWave =
            detail::evaluateScalarStratigraphicWave(stratigraphicElevation, majorFormationStratigraphyWavelengthMeters,
                                                    effectiveSeed ^ stratigraphyMajorSeedSalt);
        const double minorWave = detail::evaluateScalarStratigraphicWave(
            stratigraphicElevation, minorLedgeStratigraphyWavelengthMeters, effectiveSeed ^ stratigraphyMinorSeedSalt);
        const double rawResistance = (0.42 * supergroupWave + 0.34 * majorWave + 0.16 * minorWave) +
                                     (0.50 + static_cast<double>(inputs.stratigraphyCompositionBias));
        const double strataResistance = detail::regionalSmoothStep(0.18, 0.82, rawResistance);
        const double strataWeight = static_cast<double>(inputs.sedimentaryStratigraphyWeight);
        bedrockResistance = bedrockResistance * (1.0 - strataWeight) + strataResistance * strataWeight;
        strataErodibilityScale = 1.0 + strataWeight * ((1.85 - 1.43 * strataResistance) - 1.0);
    }
    if (inputs.igneousDikeMultiplier < 0.999f) {
        const double dikeFraction =
            (1.0 - static_cast<double>(inputs.igneousDikeMultiplier)) / (1.0 - igneousIntrusionErodibilityMultiplier);
        bedrockResistance = std::max(bedrockResistance, 0.55 + 0.38 * std::clamp(dikeFraction, 0.0, 1.0));
    }
    const double alluviumCoverWeight = detail::regionalSmoothStep(0.25, 4.0, static_cast<double>(alluviumDepthMeters));
    const double alluviumScale = 1.0 + (alluviumErodibilityBoostMultiplier - 1.0) * alluviumCoverWeight;
    const double finalErodibility = static_cast<double>(inputs.baseRockErodibilityPerYear) * strataErodibilityScale *
                                    static_cast<double>(inputs.faultErodibilityMultiplier) *
                                    static_cast<double>(inputs.igneousDikeMultiplier) * alluviumScale;
    return RegionalDynamicRockProperties{
        .erodibilityPerYear = static_cast<float>(std::max(0.0, finalErodibility)),
        .bedrockResistance = static_cast<float>(std::clamp(bedrockResistance, 0.0, 1.0)),
    };
}

} // namespace derivean::engine::regionalLandscape
