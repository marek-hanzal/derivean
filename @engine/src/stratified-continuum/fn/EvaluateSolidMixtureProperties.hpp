#pragma once

#include "branchless-math/fn/BranchlessClassification.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/schema/SolidMatrixPropertyRow.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

using ConstituentMassFractionArray = std::array<double, solidConstituentEndMemberCount>;

[[nodiscard]] inline ConstituentMassFractionArray makePureConstituentMassFractions(
    std::uint32_t solidRowIndex) noexcept {
    ConstituentMassFractionArray fractions{};
    const std::size_t boundedIndex =
        std::min<std::size_t>(static_cast<std::size_t>(solidRowIndex), solidConstituentEndMemberCount - 1U);
    fractions[boundedIndex] = 1.0;
    return fractions;
}

[[nodiscard]] inline ConstituentMassFractionArray normalizeConstituentMassFractions(
    const ConstituentMassFractionArray& rawWeights, std::uint32_t fallbackRowIndex,
    std::uint32_t& dominantRowIndexOut) noexcept {
    ConstituentMassFractionArray normalized{};
    double weightSum = 0.0;
    for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
        const double bounded = branchlessMath::sanitizeNonNegativeBranchlessDouble(rawWeights[index]);
        normalized[index] = bounded;
        weightSum += bounded;
    }
    if (!(weightSum > 0.0)) {
        const std::uint32_t boundedFallback =
            std::min<std::uint32_t>(fallbackRowIndex, static_cast<std::uint32_t>(solidConstituentEndMemberCount - 1U));
        dominantRowIndexOut = boundedFallback;
        return makePureConstituentMassFractions(boundedFallback);
    }
    const double inverseSum = 1.0 / weightSum;
    std::uint32_t dominantIndex = 0U;
    double maximumWeight = -1.0;
    for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
        normalized[index] *= inverseSum;
        branchlessMath::updateMaximumCandidateBranchlessUint32Double(static_cast<std::uint32_t>(index),
                                                                     normalized[index], dominantIndex, maximumWeight);
    }
    dominantRowIndexOut = dominantIndex;
    return normalized;
}

namespace detail {

struct ResolvedConstituentVolumeMix {
    std::uint32_t activeRows = 1U;
    std::uint32_t dominantRowIndex = 0U;
    double specificVolumeSumCubicMetersPerKilogram = 0.0;
    ConstituentMassFractionArray massFractions{};
    ConstituentMassFractionArray volumeFractions{};
};

[[nodiscard]] inline ResolvedConstituentVolumeMix computeConstituentVolumeMix(
    const ConstituentMassFractionArray& rawFractions, std::uint32_t fallbackRowIndex,
    const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    ResolvedConstituentVolumeMix mix{};
    mix.activeRows = std::min<std::uint32_t>(
        std::max<std::uint32_t>(catalog.activeSolidMaterialRowCount, 1U),
        static_cast<std::uint32_t>(std::min(maximumSolidMaterialRows, solidConstituentEndMemberCount)));
    const std::uint32_t boundedFallback = std::min(fallbackRowIndex, mix.activeRows - 1U);
    mix.massFractions = normalizeConstituentMassFractions(rawFractions, boundedFallback, mix.dominantRowIndex);
    mix.dominantRowIndex = std::min(mix.dominantRowIndex, mix.activeRows - 1U);

    double specificVolumeSum = 0.0;
    for (std::uint32_t rowIndex = 0U; rowIndex < mix.activeRows; ++rowIndex) {
        const double massFraction = mix.massFractions[rowIndex];
        if (!(massFraction > 0.0)) {
            continue;
        }
        const double grainDensity =
            std::max(catalog.solidMaterialRows[rowIndex].solidGrainDensityKilogramsPerCubicMeter, 1.0);
        const double specificVolume = massFraction / grainDensity;
        mix.volumeFractions[rowIndex] = specificVolume;
        specificVolumeSum += specificVolume;
    }
    mix.specificVolumeSumCubicMetersPerKilogram = specificVolumeSum;
    if (specificVolumeSum > 0.0) {
        const double inverseSum = 1.0 / specificVolumeSum;
        for (std::uint32_t rowIndex = 0U; rowIndex < mix.activeRows; ++rowIndex) {
            mix.volumeFractions[rowIndex] *= inverseSum;
        }
    }
    return mix;
}

} // namespace detail

// Evaluates 100% continuous physical and optical solid-matrix properties from normalized constituent solid mass
// fractions using exact harmonic solid grain density (M / V = 1 / sum(w_k / rho_k)), harmonic Kozeny-Carman
// specific surface area (1 / d_eff = sum(v_k / d_k)), and volume-fraction-weighted intensive moduli and optics.
[[nodiscard]] inline SolidMatrixPropertyRow evaluateEffectiveSolidMatrixRowForFractions(
    const ConstituentMassFractionArray& rawFractions, std::uint32_t fallbackRowIndex,
    const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    const std::uint32_t activeRows = std::min<std::uint32_t>(
        std::max<std::uint32_t>(catalog.activeSolidMaterialRowCount, 1U),
        static_cast<std::uint32_t>(std::min(maximumSolidMaterialRows, solidConstituentEndMemberCount)));
    const std::uint32_t boundedFallback = std::min(fallbackRowIndex, activeRows - 1U);
    if (boundedFallback < solidConstituentEndMemberCount && rawFractions[boundedFallback] >= 1.0 - 1.0e-15) {
        return catalog.solidMaterialRows[boundedFallback];
    }

    const detail::ResolvedConstituentVolumeMix mix =
        detail::computeConstituentVolumeMix(rawFractions, boundedFallback, catalog);
    if (mix.massFractions[mix.dominantRowIndex] >= 1.0 - 1.0e-15 ||
        !(mix.specificVolumeSumCubicMetersPerKilogram > 0.0)) {
        return catalog.solidMaterialRows[mix.dominantRowIndex];
    }

    SolidMatrixPropertyRow blended{
        .solidGrainDensityKilogramsPerCubicMeter = 1.0 / mix.specificVolumeSumCubicMetersPerKilogram,
        .characteristicGrainDiameterMeters = 0.0,
        .minimumPorosityFraction = 0.0,
        .maximumPorosityFraction = 0.0,
        .percolationCollapsePorosityThreshold = 0.0,
        .residualSaturationFraction = 0.0,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 0.0,
        .vanGenuchtenPoreSizeExponent = 0.0,
        .uncementedTensileStrengthMegapascals = 0.0,
        .cementedTensileStrengthMegapascals = 0.0,
        .shearToTensileStrengthRatio = 0.0,
        .stressLockingScaleMegapascals = 0.0,
        .baselineRecessionRateMetersPerSecond = 0.0,
        .cementationRecessionSuppressionFraction = 0.0,
        .poreSaturationRecessionAmplification = 0.0,
        .brittleDamageRecessionAmplification = 0.0,
        .reactiveSpecificSurfaceAreaPerMeter = 0.0,
        .primaryReactiveSpeciesRowIndex =
            catalog.solidMaterialRows[mix.dominantRowIndex].primaryReactiveSpeciesRowIndex,
        .solubleSolidMassFraction = 0.0,
        .dryDiffuseReflectance = 0.0,
        .dryDiffuseAlbedoRedGreenBlue = {0.0, 0.0, 0.0},
        .drySurfaceRoughness = 0.0,
        .volumetricMatterClassTag = catalog.solidMaterialRows[mix.dominantRowIndex].volumetricMatterClassTag,
        .fractureApertureAtUnitDamageMeters = 0.0,
        .fractureSpacingMeters = 0.0,
    };

    double inverseGrainDiameterSum = 0.0;
    for (std::uint32_t rowIndex = 0U; rowIndex < mix.activeRows; ++rowIndex) {
        const double volumeFraction = mix.volumeFractions[rowIndex];
        if (!(volumeFraction > 0.0)) {
            continue;
        }
        const SolidMatrixPropertyRow& row = catalog.solidMaterialRows[rowIndex];
        inverseGrainDiameterSum += volumeFraction / std::max(row.characteristicGrainDiameterMeters, 1.0e-9);
        blended.minimumPorosityFraction += volumeFraction * row.minimumPorosityFraction;
        blended.maximumPorosityFraction += volumeFraction * row.maximumPorosityFraction;
        blended.percolationCollapsePorosityThreshold += volumeFraction * row.percolationCollapsePorosityThreshold;
        blended.residualSaturationFraction += volumeFraction * row.residualSaturationFraction;
        blended.vanGenuchtenInverseCapillaryHeadPerMeter +=
            volumeFraction * row.vanGenuchtenInverseCapillaryHeadPerMeter;
        blended.vanGenuchtenPoreSizeExponent += volumeFraction * row.vanGenuchtenPoreSizeExponent;
        blended.uncementedTensileStrengthMegapascals += volumeFraction * row.uncementedTensileStrengthMegapascals;
        blended.cementedTensileStrengthMegapascals += volumeFraction * row.cementedTensileStrengthMegapascals;
        blended.shearToTensileStrengthRatio += volumeFraction * row.shearToTensileStrengthRatio;
        blended.stressLockingScaleMegapascals += volumeFraction * row.stressLockingScaleMegapascals;
        blended.baselineRecessionRateMetersPerSecond += volumeFraction * row.baselineRecessionRateMetersPerSecond;
        blended.cementationRecessionSuppressionFraction += volumeFraction * row.cementationRecessionSuppressionFraction;
        blended.poreSaturationRecessionAmplification += volumeFraction * row.poreSaturationRecessionAmplification;
        blended.brittleDamageRecessionAmplification += volumeFraction * row.brittleDamageRecessionAmplification;
        blended.reactiveSpecificSurfaceAreaPerMeter += volumeFraction * row.reactiveSpecificSurfaceAreaPerMeter;
        blended.solubleSolidMassFraction += mix.massFractions[rowIndex] * row.solubleSolidMassFraction;
        blended.dryDiffuseReflectance += volumeFraction * row.dryDiffuseReflectance;
        for (std::size_t channel = 0U; channel < 3U; ++channel) {
            blended.dryDiffuseAlbedoRedGreenBlue[channel] += volumeFraction * row.dryDiffuseAlbedoRedGreenBlue[channel];
        }
        blended.drySurfaceRoughness += volumeFraction * row.drySurfaceRoughness;
        blended.fractureApertureAtUnitDamageMeters += volumeFraction * row.fractureApertureAtUnitDamageMeters;
        blended.fractureSpacingMeters += volumeFraction * row.fractureSpacingMeters;
    }

    blended.characteristicGrainDiameterMeters =
        inverseGrainDiameterSum > 0.0 ? (1.0 / inverseGrainDiameterSum) : 1.0e-4;
    return blended;
}

[[nodiscard]] inline const SolidMatrixPropertyRow& resolveEffectiveSolidMatrixRow(
    const StratifiedColumnSpan& span, const StratifiedContinuumMaterialCatalog& catalog,
    SolidMatrixPropertyRow& blendedScratchOut) noexcept {
    const std::uint32_t activeRows = std::min<std::uint32_t>(
        std::max<std::uint32_t>(catalog.activeSolidMaterialRowCount, 1U),
        static_cast<std::uint32_t>(std::min(maximumSolidMaterialRows, solidConstituentEndMemberCount)));
    const std::uint32_t boundedFallback = std::min(span.materialPropertyRowIndex, activeRows - 1U);
    if (boundedFallback < solidConstituentEndMemberCount &&
        span.constituentSolidMassFractions[boundedFallback] >= 1.0 - 1.0e-15) {
        return catalog.solidMaterialRows[boundedFallback];
    }
    blendedScratchOut = evaluateEffectiveSolidMatrixRowForFractions(span.constituentSolidMassFractions,
                                                                    span.materialPropertyRowIndex, catalog);
    return blendedScratchOut;
}

[[nodiscard]] inline SolidMatrixPropertyRow evaluateEffectiveSolidMatrixRow(
    const StratifiedColumnSpan& span, const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    SolidMatrixPropertyRow scratch{};
    return resolveEffectiveSolidMatrixRow(span, catalog, scratch);
}

[[nodiscard]] inline double computeSpanTotalIntrinsicPermeabilitySquareMeters(
    const StratifiedColumnSpan& span, const SolidMatrixPropertyRow& solidRow) noexcept {
    const double matrixPermeability = computeKozenyCarmanPermeabilitySquareMeters(
        static_cast<double>(span.porosityFraction), solidRow.characteristicGrainDiameterMeters);
    const double fractureScale = std::max(1.0, static_cast<double>(span.fracturePermeabilityScale));
    const double fracturePermeability =
        fractureScale * computeSnowFracturePermeabilitySquareMeters(static_cast<double>(span.brittleDamageFraction),
                                                                    solidRow.fractureApertureAtUnitDamageMeters,
                                                                    solidRow.fractureSpacingMeters);
    return matrixPermeability + fracturePermeability;
}

} // namespace derivean::engine::stratifiedContinuum
