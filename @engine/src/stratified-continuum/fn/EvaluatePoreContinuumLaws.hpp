#pragma once

#include "fast-mathematics/fn/FastExponential.hpp"
#include "fast-mathematics/fn/FastPower.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/CarrierFluidPropertyRow.hpp"
#include "stratified-continuum/schema/ReactiveSoluteSpeciesRow.hpp"
#include "stratified-continuum/schema/SolidMatrixPropertyRow.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

[[nodiscard]] inline const SolidMatrixPropertyRow& resolveSolidMaterialRow(
    const StratifiedContinuumMaterialCatalog& catalog, std::uint32_t materialRowIndex) noexcept {
    const std::uint32_t boundedCount =
        std::min<std::uint32_t>(std::max<std::uint32_t>(catalog.activeSolidMaterialRowCount, 1U),
                                static_cast<std::uint32_t>(maximumSolidMaterialRows));
    return catalog.solidMaterialRows[std::min(materialRowIndex, boundedCount - 1U)];
}

[[nodiscard]] inline const CarrierFluidPropertyRow& resolveCarrierFluidRow(
    const StratifiedContinuumMaterialCatalog& catalog, std::uint32_t carrierFluidRowIndex) noexcept {
    const std::uint32_t boundedCount =
        std::min<std::uint32_t>(std::max<std::uint32_t>(catalog.activeCarrierFluidRowCount, 1U),
                                static_cast<std::uint32_t>(maximumCarrierFluidRows));
    return catalog.carrierFluidRows[std::min(carrierFluidRowIndex, boundedCount - 1U)];
}

[[nodiscard]] inline const ReactiveSoluteSpeciesRow& resolveReactiveSoluteRow(
    const StratifiedContinuumMaterialCatalog& catalog, std::uint32_t reactiveSpeciesRowIndex) noexcept {
    const std::uint32_t boundedCount =
        std::min<std::uint32_t>(std::max<std::uint32_t>(catalog.activeReactiveSoluteSpeciesCount, 1U),
                                static_cast<std::uint32_t>(maximumReactiveSoluteSpeciesCount));
    return catalog.reactiveSoluteSpeciesRows[std::min(reactiveSpeciesRowIndex, boundedCount - 1U)];
}

// Kozeny-Carman porous granular matrix permeability in m^2 (Carman 1937; docs/credits.md).
[[nodiscard]] inline double computeKozenyCarmanPermeabilitySquareMeters(
    double porosityFraction, double characteristicGrainDiameterMeters) noexcept {
    const double boundedPorosity = std::clamp(porosityFraction, 0.0, maximumPhysicalPorosityFraction);
    const double boundedDiameter = std::max(0.0, characteristicGrainDiameterMeters);
    const double solidFraction = std::max(1.0 - boundedPorosity, 1.0e-3);
    return (boundedDiameter * boundedDiameter * boundedPorosity * boundedPorosity * boundedPorosity) /
           (kozenyCarmanSphericalConstant * solidFraction * solidFraction);
}

// Parallel-plate fracture permeability in m^2 via cubic law (Snow 1969, DOI 10.1029/WR005I006P01273; docs/credits.md).
[[nodiscard]] inline double computeSnowFracturePermeabilitySquareMeters(double brittleDamageFraction,
                                                                        double fractureApertureAtUnitDamageMeters,
                                                                        double fractureSpacingMeters) noexcept {
    const double boundedDamage = std::clamp(brittleDamageFraction, 0.0, 1.0);
    const double apertureMeters = std::max(0.0, fractureApertureAtUnitDamageMeters) * boundedDamage;
    const double spacingMeters = std::max(fractureSpacingMeters, 1.0e-3);
    return (apertureMeters * apertureMeters * apertureMeters) / (snowCubicLawDenominator * spacingMeters);
}

[[nodiscard]] inline double computeTotalIntrinsicPermeabilitySquareMeters(const SolidMatrixPropertyRow& solidRow,
                                                                          double porosityFraction,
                                                                          double brittleDamageFraction) noexcept {
    return computeKozenyCarmanPermeabilitySquareMeters(porosityFraction, solidRow.characteristicGrainDiameterMeters) +
           computeSnowFracturePermeabilitySquareMeters(
               brittleDamageFraction, solidRow.fractureApertureAtUnitDamageMeters, solidRow.fractureSpacingMeters);
}

// Effective saturation Se = (S - Sr) / (1 - Sr) in [0, 1] (van Genuchten 1980; docs/credits.md).
[[nodiscard]] inline double computeEffectiveSaturationFraction(double saturationFraction,
                                                               double residualSaturationFraction) noexcept {
    const double boundedResidual = std::clamp(residualSaturationFraction, 0.0, 0.90);
    const double normalized = (saturationFraction - boundedResidual) / (1.0 - boundedResidual);
    return std::clamp(normalized, 0.0, 1.0);
}

// Young-Laplace carrier-scaled van Genuchten inverse capillary head alpha_eff in m^-1.
[[nodiscard]] inline double computeScaledVanGenuchtenAlphaPerMeter(const SolidMatrixPropertyRow& solidRow,
                                                                   const CarrierFluidPropertyRow& fluidRow) noexcept {
    const double densityRatio =
        std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0) / referenceFluidDensityKilogramsPerCubicMeter;
    const double tensionRatio =
        std::max(fluidRow.surfaceTensionNewtonsPerMeter, 1.0e-4) / referenceFluidSurfaceTensionNewtonsPerMeter;
    return std::max(solidRow.vanGenuchtenInverseCapillaryHeadPerMeter, 1.0e-4) * (densityRatio / tensionRatio);
}

// Capillary pressure head psi(Se) <= 0 in meters (van Genuchten 1980, Eq. 21,
// DOI 10.2136/sssaj1980.03615995004400050002x).
[[nodiscard]] inline double computeVanGenuchtenCapillaryHeadMeters(double effectiveSaturation,
                                                                   const SolidMatrixPropertyRow& solidRow,
                                                                   const CarrierFluidPropertyRow& fluidRow) noexcept {
    if (effectiveSaturation >= 1.0 - 1.0e-12) {
        return 0.0;
    }
    const double exponentN = std::max(solidRow.vanGenuchtenPoreSizeExponent, 1.05);
    const double exponentM = 1.0 - (1.0 / exponentN);
    const double scaledAlphaPerMeter = computeScaledVanGenuchtenAlphaPerMeter(solidRow, fluidRow);
    const double boundedSaturation = std::clamp(effectiveSaturation, minimumEffectiveSaturationForCapillaryHead, 1.0);
    const double innerTerm =
        std::max(0.0, fastMathematics::evaluateFastPower(boundedSaturation, -1.0 / exponentM) - 1.0);
    const double suctionHeadMeters =
        fastMathematics::evaluateFastPower(innerTerm, 1.0 / exponentN) / scaledAlphaPerMeter;
    return -std::min(suctionHeadMeters, maximumCapillarySuctionHeadMeters);
}

// Exact analytical inverse retention curve Se(psi) in [0, 1] (van Genuchten 1980, Eq. 21).
[[nodiscard]] inline double computeVanGenuchtenInverseEffectiveSaturation(
    double capillaryHeadMeters, const SolidMatrixPropertyRow& solidRow,
    const CarrierFluidPropertyRow& fluidRow) noexcept {
    if (capillaryHeadMeters >= 0.0) {
        return 1.0;
    }
    const double exponentN = std::max(solidRow.vanGenuchtenPoreSizeExponent, 1.05);
    const double exponentM = 1.0 - (1.0 / exponentN);
    const double scaledAlphaPerMeter = computeScaledVanGenuchtenAlphaPerMeter(solidRow, fluidRow);
    const double dimensionlessSuction = scaledAlphaPerMeter * (-capillaryHeadMeters);
    return fastMathematics::evaluateFastPower(1.0 + fastMathematics::evaluateFastPower(dimensionlessSuction, exponentN),
                                              -exponentM);
}

// Analytical capillary slope d(psi)/d(Se) >= 0 in meters used to bound explicit Darcy-Richards flux overshoot.
[[nodiscard]] inline double computeVanGenuchtenCapillaryHeadDerivativeMeters(
    double effectiveSaturation, const SolidMatrixPropertyRow& solidRow,
    const CarrierFluidPropertyRow& fluidRow) noexcept {
    const double exponentN = std::max(solidRow.vanGenuchtenPoreSizeExponent, 1.05);
    const double exponentM = 1.0 - (1.0 / exponentN);
    const double scaledAlphaPerMeter = computeScaledVanGenuchtenAlphaPerMeter(solidRow, fluidRow);
    const double boundedSaturation =
        std::clamp(effectiveSaturation, minimumEffectiveSaturationForCapillaryHead, 1.0 - 1.0e-6);
    const double innerTerm =
        std::max(1.0e-12, fastMathematics::evaluateFastPower(boundedSaturation, -1.0 / exponentM) - 1.0);
    const double derivativeMeters = fastMathematics::evaluateFastPower(innerTerm, (1.0 / exponentN) - 1.0) *
                                    fastMathematics::evaluateFastPower(boundedSaturation, -(1.0 / exponentM) - 1.0) /
                                    (scaledAlphaPerMeter * exponentN * exponentM);
    return std::clamp(derivativeMeters, 1.0e-3, 1.0e8);
}

// Mualem-van Genuchten relative permeability kr(Se) in [0, 1] (van Genuchten 1980, Eq. 8).
[[nodiscard]] inline double computeMualemVanGenuchtenRelativePermeability(
    double effectiveSaturation, double vanGenuchtenPoreSizeExponent) noexcept {
    if (effectiveSaturation <= 0.0) {
        return 0.0;
    }
    if (effectiveSaturation >= 1.0) {
        return 1.0;
    }
    const double exponentN = std::max(vanGenuchtenPoreSizeExponent, 1.05);
    const double exponentM = 1.0 - (1.0 / exponentN);
    const double complementTerm =
        std::clamp(1.0 - fastMathematics::evaluateFastPower(effectiveSaturation, 1.0 / exponentM), 0.0, 1.0);
    const double bracketTerm = 1.0 - fastMathematics::evaluateFastPower(complementTerm, exponentM);
    return std::sqrt(effectiveSaturation) * bracketTerm * bracketTerm;
}

[[nodiscard]] inline double computeCarrierFluidDynamicViscosityPascalSeconds(
    const CarrierFluidPropertyRow& fluidRow, double temperatureKelvin,
    double totalSoluteConcentrationKilogramsPerCubicMeter) noexcept {
    const double boundedTemperature = std::max(temperatureKelvin, minimumTemperatureKelvin);
    const double referenceTemperature = std::max(fluidRow.referenceTemperatureKelvin, minimumTemperatureKelvin);
    const double thermalExponent = std::clamp(fluidRow.viscosityThermalActivationKelvin *
                                                  ((1.0 / boundedTemperature) - (1.0 / referenceTemperature)),
                                              -maximumExponentMagnitude, maximumExponentMagnitude);
    const double soluteFactor = 1.0 + std::max(0.0, fluidRow.soluteViscositySensitivityCubicMetersPerKilogram) *
                                          std::max(0.0, totalSoluteConcentrationKilogramsPerCubicMeter);
    const double rawViscosity = fluidRow.referenceDynamicViscosityPascalSeconds *
                                fastMathematics::evaluateFastExponential(thermalExponent) * soluteFactor;
    return std::clamp(rawViscosity, minimumDynamicViscosityPascalSeconds, maximumDynamicViscosityPascalSeconds);
}

// Diffuse internal reflection probability p(n) via 8-point Gauss-Legendre Fresnel hemisphere quadrature
// on [0, 1] and exact radiance reciprocity p = 1 - (1 - R_ext) / n^2 (Lekner & Dorf 1988, DOI 10.1364/AO.27.001278).
[[nodiscard]] inline double computeLeknerDorfInternalReflectionProbability(double refractiveIndex) noexcept {
    if (refractiveIndex <= 1.0 + 1.0e-9) {
        return 0.0;
    }
    constexpr std::array<double, 8U> quadratureNodes{
        0.019855071751231884, 0.10166676129318663, 0.23723379504183551, 0.40828267875217510,
        0.59171732124782490,  0.76276620495816449, 0.89833323870681337, 0.98014492824876812,
    };
    constexpr std::array<double, 8U> quadratureWeights{
        0.050614268145188130, 0.111190517226687235, 0.156853322938943644, 0.181341891689180991,
        0.181341891689180991, 0.156853322938943644, 0.111190517226687235, 0.050614268145188130,
    };
    const double indexSquared = refractiveIndex * refractiveIndex;
    double externalHemisphericalReflectance = 0.0;
    for (std::size_t nodeIndex = 0U; nodeIndex < quadratureNodes.size(); ++nodeIndex) {
        const double cosineIncidence = quadratureNodes[nodeIndex];
        const double sineSquared = std::max(0.0, 1.0 - cosineIncidence * cosineIncidence);
        const double transmittedCosine = std::sqrt(std::max(0.0, 1.0 - (sineSquared / indexSquared)));
        const double perpendicularAmplitude = (cosineIncidence - refractiveIndex * transmittedCosine) /
                                              std::max(cosineIncidence + refractiveIndex * transmittedCosine, 1.0e-12);
        const double parallelAmplitude = (refractiveIndex * cosineIncidence - transmittedCosine) /
                                         std::max(refractiveIndex * cosineIncidence + transmittedCosine, 1.0e-12);
        const double fresnelReflectance =
            0.5 * (perpendicularAmplitude * perpendicularAmplitude + parallelAmplitude * parallelAmplitude);
        externalHemisphericalReflectance += quadratureWeights[nodeIndex] * 2.0 * cosineIncidence * fresnelReflectance;
    }
    return std::clamp(1.0 - ((1.0 - externalHemisphericalReflectance) / indexSquared), 0.0, 1.0);
}

// Lekner & Dorf (1988) wet-darkening reflectance multiplier R_eff / R_dry in (0, 1].
[[nodiscard]] inline double computeLeknerDorfWetDarkeningFactor(double refractiveIndex, double dryDiffuseReflectance,
                                                                double saturationFraction) noexcept {
    const double boundedSaturation = std::clamp(saturationFraction, 0.0, 1.0);
    if (refractiveIndex <= 1.0 + 1.0e-9 || boundedSaturation <= 0.0) {
        return 1.0;
    }
    const double boundedDryReflectance = std::clamp(dryDiffuseReflectance, 0.0, 0.99);
    const double normalReflectanceRatio = (refractiveIndex - 1.0) / (refractiveIndex + 1.0);
    const double airFluidFresnelReflectance = normalReflectanceRatio * normalReflectanceRatio;
    const double internalReflectionProbability = computeLeknerDorfInternalReflectionProbability(refractiveIndex);
    const double fullWetRatio = ((1.0 - airFluidFresnelReflectance) * (1.0 - internalReflectionProbability)) /
                                std::max(1.0 - internalReflectionProbability * boundedDryReflectance, 1.0e-6);
    return std::clamp(1.0 - boundedSaturation * (1.0 - fullWetRatio), 0.01, 1.0);
}

[[nodiscard]] inline double computeEffectiveTensileStrengthMegapascals(const SolidMatrixPropertyRow& solidRow,
                                                                       double cementationFraction,
                                                                       double brittleDamageFraction) noexcept {
    const double boundedCementation = std::clamp(cementationFraction, 0.0, 1.0);
    const double boundedDamage = std::clamp(brittleDamageFraction, 0.0, 1.0);
    const double intactTensileStrength = solidRow.uncementedTensileStrengthMegapascals +
                                         boundedCementation * solidRow.cementedTensileStrengthMegapascals;
    return std::max(0.0, intactTensileStrength * (1.0 - boundedDamage));
}

// Bruthans et al. (2014, DOI 10.1038/ngeo2209) exponential compressive stress-controlled recession rate in m/s.
[[nodiscard]] inline double computeBruthansRecessionRateMetersPerSecond(const SolidMatrixPropertyRow& solidRow,
                                                                        double cementationFraction,
                                                                        double saturationFraction,
                                                                        double brittleDamageFraction,
                                                                        double compressiveStressMegapascals) noexcept {
    const double boundedCementation = std::clamp(cementationFraction, 0.0, 1.0);
    const double boundedSaturation = std::clamp(saturationFraction, 0.0, 1.0);
    const double boundedDamage = std::clamp(brittleDamageFraction, 0.0, 1.0);
    const double cementationMultiplier =
        std::max(0.0, 1.0 - solidRow.cementationRecessionSuppressionFraction * boundedCementation);
    const double moistureMultiplier = 1.0 + solidRow.poreSaturationRecessionAmplification * boundedSaturation;
    const double damageMultiplier = 1.0 + solidRow.brittleDamageRecessionAmplification * boundedDamage;
    const double stressRatio =
        std::max(0.0, compressiveStressMegapascals) / std::max(solidRow.stressLockingScaleMegapascals, 1.0e-4);
    const double stressLockFactor =
        fastMathematics::evaluateFastExponential(-std::min(stressRatio, maximumExponentMagnitude));
    return std::max(0.0, solidRow.baselineRecessionRateMetersPerSecond) * cementationMultiplier * moistureMultiplier *
           damageMultiplier * stressLockFactor;
}

} // namespace derivean::engine::stratifiedContinuum
