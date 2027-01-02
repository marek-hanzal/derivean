#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline bool isCompetingTerrestrialArchetype(ArchetypeIdentifier identifier) noexcept {
    return identifier != ArchetypeIdentifier::Fallback && identifier != ArchetypeIdentifier::MoltenSilicateOcean &&
           identifier != ArchetypeIdentifier::LiquidWaterOcean;
}

[[nodiscard]] inline std::array<double, archetypeIdentifierCount> evaluateAllTerrestrialTopographicAffinityBiases(
    const multiscaleField::MultiscaleFieldContext& multiscaleContext, double steepSlopeFraction) noexcept {
    const double ridgeSpine = sanitizeClampedUnitDouble(multiscaleContext.meso.ridgeSpineFactor);
    const double valleyFloor = sanitizeClampedUnitDouble(multiscaleContext.meso.valleyFloorWeight);
    const double plateauEscarpment = sanitizeClampedUnitDouble(multiscaleContext.meso.plateauEscarpmentWeight);
    const double drainageProximity = sanitizeClampedUnitDouble(multiscaleContext.meso.drainageChannelProximity);
    const double outcropExposure = sanitizeClampedUnitDouble(multiscaleContext.site.outcropExposureWeight);
    const double escarpmentRim = sanitizeClampedUnitDouble(multiscaleContext.site.escarpmentRimWeight);
    const double channelBench = sanitizeClampedUnitDouble(multiscaleContext.site.channelBenchWeight);
    const double signedRidgeContrast = ridgeSpine - valleyFloor;

    std::array<double, archetypeIdentifierCount> biases{};
    biases[archetypeIdentifierIndex(ArchetypeIdentifier::OrogenicFoldBelt)] =
        0.135 * signedRidgeContrast + 0.045 * outcropExposure + 0.030 * steepSlopeFraction;
    biases[archetypeIdentifierIndex(ArchetypeIdentifier::JointedArenitePillarField)] =
        0.125 * (branchlessMath::maximumBranchlessDouble(0.60 * plateauEscarpment + 0.40 * escarpmentRim,
                                                         0.75 * ridgeSpine) -
                 0.85 * valleyFloor) +
        0.035 * outcropExposure + 0.020 * steepSlopeFraction;
    biases[archetypeIdentifierIndex(ArchetypeIdentifier::GlacialCryosphereTrough)] = 0.065 * signedRidgeContrast;
    biases[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)] =
        0.075 * drainageProximity - 0.085 * signedRidgeContrast;
    biases[archetypeIdentifierIndex(ArchetypeIdentifier::CarbonateCascadeTerrace)] =
        -0.095 * signedRidgeContrast + 0.030 * channelBench;
    biases[archetypeIdentifierIndex(ArchetypeIdentifier::HumusCanopyFloor)] =
        0.125 * valleyFloor + 0.045 * channelBench - 0.115 * ridgeSpine - 0.055 * plateauEscarpment -
        0.035 * steepSlopeFraction;
    return biases;
}

[[nodiscard]] inline double evaluateTerrestrialTopographicAffinityBias(
    ArchetypeIdentifier identifier, const multiscaleField::MultiscaleFieldContext& multiscaleContext,
    double steepSlopeFraction) noexcept {
    const std::array<double, archetypeIdentifierCount> biases =
        evaluateAllTerrestrialTopographicAffinityBiases(multiscaleContext, steepSlopeFraction);
    return biases[archetypeIdentifierIndex(identifier)];
}

// Sharp height-, slope-, and multiscale-field-guided C1 partition-of-unity geological contact competition
// (inspired by Peytavie et al. 2009 & Genevaux et al. 2013; docs/credits.md): narrows multi-kilometer linear column
// blends into crisp ~150-400 m natural geological contacts while strictly preserving fluid phase boundaries,
// zero-fallback coverage, C1 continuity across chunk borders, and deterministic bitwise replay.
[[nodiscard]] inline std::array<double, archetypeIdentifierCount> sharpenRegionalArchetypeWeights(
    const std::array<double, archetypeIdentifierCount>& rawAffinities, const WorldArchetypeContext& worldContext,
    const multiscaleField::MultiscaleFieldContext& multiscaleContext) noexcept {
    std::array<double, archetypeIdentifierCount> linearShares{};
    double totalAffinity = 0.0;
    for (const double affinity : rawAffinities) {
        totalAffinity += std::max(0.0, sanitizeFiniteDouble(affinity, 0.0));
    }
    if (!(totalAffinity > 1.0e-6)) {
        linearShares[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)] = 1.0;
        return linearShares;
    }

    const double inverseTotal = 1.0 / totalAffinity;
    std::size_t activeSlotCount = 0U;
    std::size_t activeTerrestrialCount = 0U;
    double terrestrialShareSum = 0.0;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
        const double share = sanitizeNonNegativeDouble(rawAffinities[slotIndex]) * inverseTotal;
        linearShares[slotIndex] = share;
        const bool isActiveSlot = share > 1.0e-5;
        const bool isActiveTerrestrial = isActiveSlot & isCompetingTerrestrialArchetype(identifier);
        activeSlotCount += static_cast<std::size_t>(isActiveSlot);
        activeTerrestrialCount += static_cast<std::size_t>(isActiveTerrestrial);
        terrestrialShareSum += branchlessMath::selectBranchlessDouble(isActiveTerrestrial, share, 0.0);
    }
    if (activeSlotCount <= 1U) {
        return linearShares;
    }

    // Preserve authoritative hydrostatic ocean and molten silicate phase fractions identically.
    const std::size_t fallbackSlot = archetypeIdentifierIndex(ArchetypeIdentifier::Fallback);
    const std::size_t moltenSlot = archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean);
    const std::size_t waterSlot = archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean);
    const double fixedFluidShare = linearShares[moltenSlot] + linearShares[waterSlot];
    const double nonFluidBudget = std::max(0.0, 1.0 - fixedFluidShare);
    if (!(nonFluidBudget > 1.0e-6) || !(terrestrialShareSum > 1.0e-6)) {
        return linearShares;
    }

    // Smoothly suppress tiny residual Fallback dilution when terrestrial archetypes dominate (> 55% of dry land).
    const double rawFallbackShare = linearShares[fallbackSlot];
    const double terrestrialDryFraction = std::clamp(terrestrialShareSum / nonFluidBudget, 0.0, 1.0);
    const double effectiveFallbackShare =
        rawFallbackShare * (1.0 - evaluateHermiteSmoothStep(0.55, 0.88, terrestrialDryFraction));
    const double terrestrialBudget = std::max(0.0, nonFluidBudget - effectiveFallbackShare);

    std::array<double, archetypeIdentifierCount> outputWeights{};
    outputWeights[moltenSlot] = linearShares[moltenSlot];
    outputWeights[waterSlot] = linearShares[waterSlot];
    outputWeights[fallbackSlot] = effectiveFallbackShare;

    if (activeTerrestrialCount <= 1U) {
        for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
            if (!isCompetingTerrestrialArchetype(identifier)) {
                continue;
            }
            const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
            if (linearShares[slotIndex] > 1.0e-5) {
                outputWeights[slotIndex] = terrestrialBudget;
                break;
            }
        }
        return outputWeights;
    }

    const core::Vector3Double unitDirection = sanitizeUnitDirectionVector(worldContext.unitDirection);
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);
    const std::uint64_t seed = worldContext.planetSeed;

    const double steepSlopeFraction =
        evaluateHermiteSmoothStep(0.02, 0.14, sanitizeNonNegativeDouble(worldContext.localSlopeGradient));
    const std::array<double, archetypeIdentifierCount> topographicBiases =
        evaluateAllTerrestrialTopographicAffinityBiases(multiscaleContext, steepSlopeFraction);

    std::array<double, archetypeIdentifierCount> relativeShares{};
    std::array<double, archetypeIdentifierCount> competitiveScores{};
    double maximumScore = -1.0e9;
    const double inverseTerrestrialSum = 1.0 / terrestrialShareSum;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        if (!isCompetingTerrestrialArchetype(identifier)) {
            continue;
        }
        const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
        const double relativeShare = linearShares[slotIndex] * inverseTerrestrialSum;
        relativeShares[slotIndex] = relativeShare;
        if (!(relativeShare > 1.0e-5)) {
            continue;
        }
        // Smooth competition envelope: peaks at 1.0 along 50/50 contacts, vanishes cleanly as share -> 0 or 1 so pure
        // interiors and dominant test classifications can never flip.
        const double competitionEnvelope = 4.0 * relativeShare * (1.0 - relativeShare);
        const std::uint64_t slotSalt =
            mixSplitMix64Bits(seed ^ (static_cast<std::uint64_t>(slotIndex + 1U) * 0x9E3779B97F4A7C15ULL));
        const double lobeNoise =
            evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 2'150.0, slotSalt ^ 0x434F4E5431ULL);
        const double contactWarp =
            evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 580.0, slotSalt ^ 0x434F4E5432ULL);
        const double fineContactDetail =
            evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 210.0, slotSalt ^ 0x434F4E5433ULL);
        const double organicContactPerturbation = 0.085 * lobeNoise + 0.065 * contactWarp + 0.030 * fineContactDetail;
        const double topographicBias = topographicBiases[slotIndex];
        const double score = relativeShare + competitionEnvelope * (organicContactPerturbation + topographicBias);
        competitiveScores[slotIndex] = score;
        maximumScore = std::max(maximumScore, score);
    }

    // Temperature-controlled C1 Boltzmann competition (beta = 22 -> ~150-350 m natural geological contact width) with
    // smooth zero-support guard and C1 compact-support tail pruning (< 0.2% snaps cleanly to 0 for single-archetype
    // shader purity and compilation speed).
    constexpr double competitionInverseTemperature = 22.0;
    std::array<double, archetypeIdentifierCount> rawSharpened{};
    double rawSharpenedSum = 0.0;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        if (!isCompetingTerrestrialArchetype(identifier)) {
            continue;
        }
        const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
        const double relativeShare = relativeShares[slotIndex];
        if (!(relativeShare > 1.0e-5)) {
            continue;
        }
        const double zeroSupportGuard =
            evaluateHermiteSmoothStep(0.0, 0.05, relativeShare) * std::pow(relativeShare, 0.80);
        const double weight =
            zeroSupportGuard * std::exp(competitionInverseTemperature * (competitiveScores[slotIndex] - maximumScore));
        rawSharpened[slotIndex] = weight;
        rawSharpenedSum += weight;
    }

    if (!(rawSharpenedSum > 1.0e-12)) {
        return linearShares;
    }
    const double inverseRawSum = 1.0 / rawSharpenedSum;
    double prunedSum = 0.0;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        if (!isCompetingTerrestrialArchetype(identifier)) {
            continue;
        }
        const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
        const double normalized = rawSharpened[slotIndex] * inverseRawSum;
        const double pruned = normalized * evaluateHermiteSmoothStep(0.002, 0.012, normalized);
        rawSharpened[slotIndex] = pruned;
        prunedSum += pruned;
    }
    if (!(prunedSum > 1.0e-12)) {
        return linearShares;
    }
    const double scaleToBudget = terrestrialBudget / prunedSum;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        if (!isCompetingTerrestrialArchetype(identifier)) {
            continue;
        }
        const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
        outputWeights[slotIndex] = rawSharpened[slotIndex] * scaleToBudget;
    }
    return outputWeights;
}

} // namespace derivean::engine::terrainArchetypes::detail
