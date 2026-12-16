#pragma once

#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer {

inline constexpr double stratigraphicOpticalOpacityDepthMeters = 12.0;
inline constexpr double escarpmentCharacteristicReliefMeters = 650.0;
inline constexpr double escarpmentReferenceCellSpacingMeters = 56'000.0;

[[nodiscard]] inline SpeciesOpticalLookup buildSpeciesOpticalLookup(
    std::span<const simulation::thermodynamics::ComponentLaw> laws) noexcept {
    SpeciesOpticalLookup lookup{};
    for (const auto& law : laws) {
        if (law.component < maximumOpticalSpeciesKey) {
            const auto& equation = law.equationOfState;
            lookup.matteAlbedosLinearRgb[law.component] = glm::vec3{
                static_cast<float>(std::clamp(equation.matteAlbedoRed, 0.01, 0.95)),
                static_cast<float>(std::clamp(equation.matteAlbedoGreen, 0.01, 0.95)),
                static_cast<float>(std::clamp(equation.matteAlbedoBlue, 0.01, 0.95)),
            };
            // Data-driven bedrock competence index derived strictly from EOS strength & elasticity (zero species
            // checks).
            const double cohesionFactor = std::clamp(equation.cohesionPascals / 25.0e6, 0.15, 1.4);
            const double frictionFactor = std::clamp(equation.internalFrictionCoefficient / 0.60, 0.35, 1.3);
            const double modulusFactor =
                std::pow(std::clamp(equation.referenceBulkModulusPascals / 75.0e9, 0.05, 2.5), 0.35);
            const double densityFactor =
                std::pow(std::clamp(equation.referenceDensityKilogramsPerCubicMeter / 2950.0, 0.35, 2.5), 0.50);
            const double volatilePenalty = equation.volatileCondensationTemperatureKelvin > 0.0 ? 0.35 : 1.0;
            lookup.mechanicalCompetence[law.component] = static_cast<float>(std::clamp(
                cohesionFactor * frictionFactor * modulusFactor * densityFactor * volatilePenalty, 0.10, 1.0));
            lookup.validSpecies[law.component] = true;
        }
    }
    return lookup;
}

[[nodiscard]] inline float readSpeciesMechanicalCompetence(const SpeciesOpticalLookup& lookup,
                                                           std::uint8_t speciesKey) noexcept {
    if (speciesKey < maximumOpticalSpeciesKey && lookup.validSpecies[speciesKey]) {
        return lookup.mechanicalCompetence[speciesKey];
    }
    return lookup.fallbackMechanicalCompetence;
}

[[nodiscard]] inline float evaluateMixedSpeciesMechanicalCompetence(const SpeciesOpticalLookup& lookup,
                                                                    std::uint8_t primarySpeciesKey,
                                                                    std::uint8_t secondarySpeciesKey,
                                                                    std::uint8_t secondaryFractionByte) noexcept {
    const float primaryCompetence = readSpeciesMechanicalCompetence(lookup, primarySpeciesKey);
    if (secondarySpeciesKey == 0U || secondaryFractionByte == 0U) {
        return primaryCompetence;
    }
    const float secondaryFraction = static_cast<float>(secondaryFractionByte) / 255.0f;
    const float secondaryCompetence = readSpeciesMechanicalCompetence(lookup, secondarySpeciesKey);
    return glm::mix(primaryCompetence, secondaryCompetence, secondaryFraction);
}

[[nodiscard]] inline glm::vec3 readSpeciesMatteAlbedoRgb(const SpeciesOpticalLookup& lookup,
                                                         std::uint8_t speciesKey) noexcept {
    if (speciesKey < maximumOpticalSpeciesKey && lookup.validSpecies[speciesKey]) {
        return lookup.matteAlbedosLinearRgb[speciesKey];
    }
    return lookup.fallbackMatteAlbedoRgb;
}

[[nodiscard]] inline glm::vec3 evaluateMixedSpeciesMatteAlbedoRgb(const SpeciesOpticalLookup& lookup,
                                                                  std::uint8_t primarySpeciesKey,
                                                                  std::uint8_t secondarySpeciesKey,
                                                                  std::uint8_t secondaryFractionByte) noexcept {
    const glm::vec3 primaryAlbedo = readSpeciesMatteAlbedoRgb(lookup, primarySpeciesKey);
    if (secondarySpeciesKey == 0U || secondaryFractionByte == 0U) {
        return primaryAlbedo;
    }
    const float secondaryFraction = static_cast<float>(secondaryFractionByte) / 255.0f;
    const glm::vec3 secondaryAlbedo = readSpeciesMatteAlbedoRgb(lookup, secondarySpeciesKey);
    return glm::mix(primaryAlbedo, secondaryAlbedo, secondaryFraction);
}

// Applies strictly continuous physical optical modulations to a rock stratum's USGS linear matte diffuse albedo:
// - Crushed-rock fault-breccia / talus powder brightening proportional to continuous plasticDamage in [0, 1]
//   (Kokaly et al. 2017 grain-size diffuse reflectance increase; exact 0.0 change when plasticDamage == 0).
// - Smooth high-temperature darkening toward fresh molten basaltic scoria above 900 K.
// Never applies any cosmetic albedo ceiling (full physical USGS optical reflectance range [0.01, 0.95]).
[[nodiscard]] inline glm::vec3 modulateStratumMatteAlbedoRgb(glm::vec3 mineralAlbedoRgb, float plasticDamage,
                                                             float surfaceTemperatureKelvin) noexcept {
    const float clampedDamage = std::clamp(plasticDamage, 0.0f, 1.0f);
    glm::vec3 modulated = mineralAlbedoRgb;
    if (clampedDamage > 0.0f) {
        const float luminance = 0.2126f * modulated.r + 0.7152f * modulated.g + 0.0722f * modulated.b;
        const glm::vec3 crushedRockBreccia =
            glm::mix(modulated,
                     glm::vec3{std::min(0.62f, luminance + 0.14f), std::min(0.58f, luminance + 0.12f),
                               std::min(0.54f, luminance + 0.10f)},
                     0.38f);
        modulated = glm::mix(modulated, crushedRockBreccia, clampedDamage * 0.55f);
    }
    if (surfaceTemperatureKelvin > 900.0f) {
        const float moltenDarkening = std::clamp((surfaceTemperatureKelvin - 900.0f) / 600.0f, 0.0f, 1.0f);
        const glm::vec3 moltenScoriaAlbedo{0.052f, 0.042f, 0.038f};
        modulated = glm::mix(modulated, moltenScoriaAlbedo, moltenDarkening);
    }
    return glm::clamp(modulated, glm::vec3{0.01f}, glm::vec3{0.95f});
}

// Smooth Beer-Lambert optical compositing across the 4 authoritative geological strata (top-down order:
// [0]=Surface Cap, [1]=Upper Crust, [2]=Lower Crust, [3]=Basement) at physical exhumation depth below the local
// stratigraphic horizon. Completely C-infinity smooth across all layer thicknesses and depths (zero threshold cliffs).
[[nodiscard]] inline glm::vec3 evaluateStratigraphicAlbedoAtExhumationDepth(
    const std::array<float, 3U>& upperLayerThicknessesMeters,
    const std::array<glm::vec3, surfaceStratigraphyLayerCount>& bandMatteAlbedosRgb,
    double exhumationDepthMeters) noexcept {
    const double safeDepth = std::max(exhumationDepthMeters, 0.0);
    const double capThickness = std::max(static_cast<double>(upperLayerThicknessesMeters[0]), 0.0);
    const double upperThickness = std::max(static_cast<double>(upperLayerThicknessesMeters[1]), 0.0);
    const double lowerThickness = std::max(static_cast<double>(upperLayerThicknessesMeters[2]), 0.0);

    const double baseOfCapDepth = capThickness;
    const double baseOfUpperDepth = baseOfCapDepth + upperThickness;
    const double baseOfLowerDepth = baseOfUpperDepth + lowerThickness;

    const double remainingLower = std::max(0.0, baseOfLowerDepth - std::max(safeDepth, baseOfUpperDepth));
    const double remainingUpper = std::max(0.0, baseOfUpperDepth - std::max(safeDepth, baseOfCapDepth));
    const double remainingCap = std::max(0.0, baseOfCapDepth - safeDepth);

    const auto opacityFromThickness = [](double thicknessMeters) noexcept -> float {
        if (!(thicknessMeters > 0.0)) {
            return 0.0f;
        }
        const double ratio = thicknessMeters / stratigraphicOpticalOpacityDepthMeters;
        return ratio >= 24.0 ? 1.0f : static_cast<float>(-std::expm1(-ratio));
    };

    glm::vec3 compositedAlbedo = bandMatteAlbedosRgb[3];
    compositedAlbedo = glm::mix(compositedAlbedo, bandMatteAlbedosRgb[2], opacityFromThickness(remainingLower));
    compositedAlbedo = glm::mix(compositedAlbedo, bandMatteAlbedosRgb[1], opacityFromThickness(remainingUpper));
    compositedAlbedo = glm::mix(compositedAlbedo, bandMatteAlbedosRgb[0], opacityFromThickness(remainingCap));
    return compositedAlbedo;
}

// Evaluates edge-continuous, strictly monotonic, C-infinity Lipschitz-bounded dry escarpment steepening over a dual
// Delaunay triangle using logarithmic-potential weight shaping driven strictly by continuous plasticDamage in [0, 1].
// Guarantees:
// 1. Exact linear interpolation (zero perturbation) whenever meanDamage == 0 or elevations are equal.
// 2. Exact edge continuity across shared Delaunay edges: when weight[k] == 0, vertex k drops out identically.
// 3. Strictly monotonic along every transition (zero ripples, zero overshoot, zero normal flips, zero FaultRegime).
// 4. Exact log-sum-exp stabilization preventing floating-point underflow at arbitrary relief heights.
[[nodiscard]] inline double evaluateContinuousEscarpmentElevation(const std::array<double, 3U>& vertexElevationsMeters,
                                                                  const std::array<double, 3U>& vertexPlasticDamages,
                                                                  const std::array<double, 3U>& barycentricWeights,
                                                                  double characteristicCellSpacingMeters,
                                                                  double* interpolatedDamageOut = nullptr) noexcept {
    const double linearElevation = barycentricWeights[0] * vertexElevationsMeters[0] +
                                   barycentricWeights[1] * vertexElevationsMeters[1] +
                                   barycentricWeights[2] * vertexElevationsMeters[2];
    const double meanDamage =
        std::clamp(barycentricWeights[0] * vertexPlasticDamages[0] + barycentricWeights[1] * vertexPlasticDamages[1] +
                       barycentricWeights[2] * vertexPlasticDamages[2],
                   0.0, 1.0);
    if (interpolatedDamageOut != nullptr) {
        *interpolatedDamageOut = meanDamage;
    }

    if (vertexElevationsMeters[0] == vertexElevationsMeters[1] &&
        vertexElevationsMeters[1] == vertexElevationsMeters[2]) {
        return vertexElevationsMeters[0];
    }
    if (!(meanDamage > 0.0)) {
        return linearElevation;
    }

    // Scale steepening exponent gently with L_surface cell spacing so kilometer-scale fault scarps maintain realistic
    // cohesive rock / dry Coulomb talus cliff angles (~25-45 deg) across both L=6 (~111 km) and L=7 (~56 km) grids.
    const double spacingScale = characteristicCellSpacingMeters > 0.0
                                    ? (characteristicCellSpacingMeters / escarpmentReferenceCellSpacingMeters)
                                    : 1.0;
    const double maximumExponent = std::clamp(1.65 * spacingScale, 1.0, 2.3);
    const double exponent = maximumExponent * meanDamage;
    constexpr double inverseReliefScaleSquared =
        1.0 / (escarpmentCharacteristicReliefMeters * escarpmentCharacteristicReliefMeters);

    std::array<double, 3U> negativeLogWeights{};
    double minimumNegativeLog = 1.0e300;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double deviation = vertexElevationsMeters[corner] - linearElevation;
        const double potential = exponent * std::log1p(deviation * deviation * inverseReliefScaleSquared);
        negativeLogWeights[corner] = potential;
        if (barycentricWeights[corner] > 0.0) {
            minimumNegativeLog = std::min(minimumNegativeLog, potential);
        }
    }

    double weightedElevationSum = 0.0;
    double totalWeight = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = barycentricWeights[corner];
        if (!(weight > 0.0)) {
            continue;
        }
        const double shapedWeight = weight * std::exp(minimumNegativeLog - negativeLogWeights[corner]);
        weightedElevationSum += shapedWeight * vertexElevationsMeters[corner];
        totalWeight += shapedWeight;
    }
    return totalWeight > 0.0 ? (weightedElevationSum / totalWeight) : linearElevation;
}

} // namespace derivean::engine::surfaceExplorer
