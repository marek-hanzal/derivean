#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

// Blends two horizons with exact bitwise mass addition across all 8 conserved areal mass densities, solid-volume
// weighted porosity, mass-weighted diagenetic/mechanical/provenance state, and preserved basal unconformity of lower.
[[nodiscard]] inline StratigraphicHorizonUnit mergeStratigraphicHorizonUnits(
    const StratigraphicHorizonUnit& lowerUnit, const StratigraphicHorizonUnit& upperUnit,
    bool preserveOlderProvenance = true) noexcept {
    const auto lowerSummary = evaluateHorizonMassAndThickness(lowerUnit);
    const auto upperSummary = evaluateHorizonMassAndThickness(upperUnit);
    const double lowerMass = lowerSummary.solidBulkMassPerAreaKilogramsPerSquareMeter;
    const double upperMass = upperSummary.solidBulkMassPerAreaKilogramsPerSquareMeter;
    const double totalMass = lowerMass + upperMass;

    StratigraphicHorizonUnit merged{};
    merged.maficSilicateMassPerAreaKilogramsPerSquareMeter = lowerUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                                             upperUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter;
    merged.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
        lowerUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter +
        upperUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
    merged.coarseClasticMassPerAreaKilogramsPerSquareMeter = lowerUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter +
                                                             upperUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
    merged.fineClasticMassPerAreaKilogramsPerSquareMeter = lowerUnit.fineClasticMassPerAreaKilogramsPerSquareMeter +
                                                           upperUnit.fineClasticMassPerAreaKilogramsPerSquareMeter;
    merged.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
        lowerUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter +
        upperUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
    merged.evaporiteMassPerAreaKilogramsPerSquareMeter =
        lowerUnit.evaporiteMassPerAreaKilogramsPerSquareMeter + upperUnit.evaporiteMassPerAreaKilogramsPerSquareMeter;
    merged.surfaceIronMassPerAreaKilogramsPerSquareMeter = lowerUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter +
                                                           upperUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
    merged.poreFluidMassPerAreaKilogramsPerSquareMeter =
        lowerUnit.poreFluidMassPerAreaKilogramsPerSquareMeter + upperUnit.poreFluidMassPerAreaKilogramsPerSquareMeter;
    merged.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
        lowerUnit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +
        upperUnit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
    merged.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
        lowerUnit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +
        upperUnit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
    merged.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
        lowerUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +
        upperUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
    syncStratigraphicUnitSoluteFractionsFromMasses(merged);

    const double totalBulkThickness = lowerSummary.bulkThicknessMeters + upperSummary.bulkThicknessMeters;
    const double totalSolidVolume =
        lowerSummary.solidGrainVolumePerAreaMeters + upperSummary.solidGrainVolumePerAreaMeters;
    if (totalBulkThickness > 0.0 && totalSolidVolume > 0.0) {
        const double combinedPorosity = std::clamp(1.0 - (totalSolidVolume / totalBulkThickness), 0.0,
                                                   static_cast<double>(maximumStratigraphicPorosityFraction));
        merged.porosityFraction = static_cast<float>(combinedPorosity);
    }

    if (totalMass > 0.0) {
        const double lowerWeight = lowerMass / totalMass;
        const double upperWeight = upperMass / totalMass;
        merged.cementationFraction = static_cast<float>(lowerWeight * lowerUnit.cementationFraction +
                                                        upperWeight * upperUnit.cementationFraction);
        merged.brittleDamageFraction = static_cast<float>(lowerWeight * lowerUnit.brittleDamageFraction +
                                                          upperWeight * upperUnit.brittleDamageFraction);
        merged.fabricCoherenceFraction = static_cast<float>(lowerWeight * lowerUnit.fabricCoherenceFraction +
                                                            upperWeight * upperUnit.fabricCoherenceFraction);
        // Circular vector mean for fabric strike (axial: 2*theta) and transport azimuth (directional: theta), skipping
        // trig when orientations are identical or fabric coherence is absent.
        if (lowerUnit.fabricStrikeRadians == upperUnit.fabricStrikeRadians ||
            (!(lowerUnit.fabricCoherenceFraction > 0.0F) && !(upperUnit.fabricCoherenceFraction > 0.0F))) {
            merged.fabricStrikeRadians =
                (lowerUnit.fabricCoherenceFraction > 0.0F || upperUnit.fabricCoherenceFraction > 0.0F)
                    ? lowerUnit.fabricStrikeRadians
                    : 0.0F;
        } else {
            const double strikeCosine = lowerWeight * std::cos(2.0 * lowerUnit.fabricStrikeRadians) +
                                        upperWeight * std::cos(2.0 * upperUnit.fabricStrikeRadians);
            const double strikeSine = lowerWeight * std::sin(2.0 * lowerUnit.fabricStrikeRadians) +
                                      upperWeight * std::sin(2.0 * upperUnit.fabricStrikeRadians);
            merged.fabricStrikeRadians = static_cast<float>(0.5 * std::atan2(strikeSine, strikeCosine));
        }
        if (lowerUnit.transportSourceAzimuthRadians == upperUnit.transportSourceAzimuthRadians) {
            merged.transportSourceAzimuthRadians = lowerUnit.transportSourceAzimuthRadians;
        } else {
            const double azimuthCosine = lowerWeight * std::cos(lowerUnit.transportSourceAzimuthRadians) +
                                         upperWeight * std::cos(upperUnit.transportSourceAzimuthRadians);
            const double azimuthSine = lowerWeight * std::sin(lowerUnit.transportSourceAzimuthRadians) +
                                       upperWeight * std::sin(upperUnit.transportSourceAzimuthRadians);
            merged.transportSourceAzimuthRadians = static_cast<float>(std::atan2(azimuthSine, azimuthCosine));
        }
        merged.depositionLocalizationFraction =
            static_cast<float>(lowerWeight * lowerUnit.depositionLocalizationFraction +
                               upperWeight * upperUnit.depositionLocalizationFraction);
        merged.depositionTimeGigayears =
            preserveOlderProvenance
                ? (lowerMass > 0.0 ? lowerUnit.depositionTimeGigayears : upperUnit.depositionTimeGigayears)
                : static_cast<float>(lowerWeight * lowerUnit.depositionTimeGigayears +
                                     upperWeight * upperUnit.depositionTimeGigayears);
        merged.causalHistoryEventIdentifier =
            lowerMass >= upperMass ? lowerUnit.causalHistoryEventIdentifier : upperUnit.causalHistoryEventIdentifier;
    } else {
        merged.cementationFraction = 1.0F;
    }
    merged.basalUnconformitySharpness = lowerUnit.basalUnconformitySharpness;
    clampStratigraphicHorizonUnitInPlace(merged);
    return merged;
}

// Deterministic rheological compatibility cost between two adjacent buried units (lower cost merges first, strongly
// preferring the deepest compatible same-lithology pair while preserving crystalline/sedimentary contacts and sharp
// unconformities).
[[nodiscard]] inline double evaluateAdjacentUnitMergeCost(const StratigraphicHorizonUnit& lowerUnit,
                                                          const StratigraphicHorizonUnit& upperUnit,
                                                          std::uint32_t lowerIndex) noexcept {
    const bool lowerCrystalline = isCrystallineDominatedUnit(lowerUnit);
    const bool upperCrystalline = isCrystallineDominatedUnit(upperUnit);
    const auto lowerLithology = classifyHorizonDominantLithology(lowerUnit);
    const auto upperLithology = classifyHorizonDominantLithology(upperUnit);

    double cost = 0.20 * static_cast<double>(lowerIndex);
    if (lowerCrystalline != upperCrystalline) {
        cost += 8.0;
    } else if (!lowerCrystalline) {
        cost += 1.0;
    }
    if (lowerLithology != upperLithology) {
        cost += 2.5;
    }
    cost += std::abs(static_cast<double>(lowerUnit.porosityFraction - upperUnit.porosityFraction));
    cost += std::abs(static_cast<double>(lowerUnit.cementationFraction - upperUnit.cementationFraction));
    cost += 2.5 * static_cast<double>(upperUnit.basalUnconformitySharpness);
    return cost;
}

// Deterministically merges the two deepest rheologically closest buried units in a column at capacity 16 (never
// merging the exposed top unit), conserving exact mass sums across all constituents and pore fluid.
inline void mergeDeepestCompatibleHorizonPair(ColumnStratigraphyState& state, std::size_t columnIndex) noexcept {
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    if (activeCount < 2U) {
        return;
    }
    // Keep the top exposed unit intact when >= 3 units exist; otherwise merge units 0 and 1.
    const std::uint32_t lastCandidateLower = activeCount >= 3U ? static_cast<std::uint32_t>(activeCount - 3U) : 0U;
    std::uint32_t bestLowerIndex = 0U;
    double bestCost = 1.0e30;
    for (std::uint32_t lowerIndex = 0U; lowerIndex <= lastCandidateLower; ++lowerIndex) {
        const StratigraphicHorizonUnit lowerUnit = readStratigraphicHorizonUnit(state, columnIndex, lowerIndex);
        const StratigraphicHorizonUnit upperUnit = readStratigraphicHorizonUnit(state, columnIndex, lowerIndex + 1U);
        const double candidateCost = evaluateAdjacentUnitMergeCost(lowerUnit, upperUnit, lowerIndex);
        if (candidateCost < bestCost) {
            bestCost = candidateCost;
            bestLowerIndex = lowerIndex;
        }
    }

    const StratigraphicHorizonUnit mergedUnit =
        mergeStratigraphicHorizonUnits(readStratigraphicHorizonUnit(state, columnIndex, bestLowerIndex),
                                       readStratigraphicHorizonUnit(state, columnIndex, bestLowerIndex + 1U), true);
    writeStratigraphicHorizonUnit(state, columnIndex, bestLowerIndex, mergedUnit);
    for (std::uint32_t shiftIndex = bestLowerIndex + 1U; shiftIndex + 1U < activeCount; ++shiftIndex) {
        writeStratigraphicHorizonUnit(state, columnIndex, shiftIndex,
                                      readStratigraphicHorizonUnit(state, columnIndex, shiftIndex + 1U));
    }
    clearStratigraphicHorizonSlot(state, columnIndex, static_cast<std::uint32_t>(activeCount - 1U));
    state.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(activeCount - 1U);
}

// Scales all 8 conserved areal mass fields of one stratigraphic horizon unit for conservative advection transfers.
[[nodiscard]] inline StratigraphicHorizonUnit scaleStratigraphicUnitForTransfer(const StratigraphicHorizonUnit& source,
                                                                                double basaltScale, double felsicScale,
                                                                                double ironScale,
                                                                                double volatileScale) noexcept {
    StratigraphicHorizonUnit scaled = source;
    const double sourceSilicate = source.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                  source.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
    scaled.maficSilicateMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.maficSilicateMassPerAreaKilogramsPerSquareMeter * basaltScale);
    scaled.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.felsicSilicateMassPerAreaKilogramsPerSquareMeter * felsicScale);
    const double scaledSilicate = scaled.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                  scaled.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
    const double clasticScale = sourceSilicate > 0.0 ? std::max(0.0, scaledSilicate / sourceSilicate) : 0.0;
    scaled.coarseClasticMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.coarseClasticMassPerAreaKilogramsPerSquareMeter * clasticScale);
    scaled.fineClasticMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.fineClasticMassPerAreaKilogramsPerSquareMeter * clasticScale);
    scaled.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter * volatileScale);
    scaled.evaporiteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.evaporiteMassPerAreaKilogramsPerSquareMeter * volatileScale);
    scaled.surfaceIronMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.surfaceIronMassPerAreaKilogramsPerSquareMeter * ironScale);
    scaled.poreFluidMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.poreFluidMassPerAreaKilogramsPerSquareMeter * volatileScale);
    scaled.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * volatileScale);
    scaled.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * volatileScale);
    scaled.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, source.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * volatileScale);
    syncStratigraphicUnitSoluteFractionsFromMasses(scaled);
    clampStratigraphicHorizonUnitInPlace(scaled);
    return scaled;
}

} // namespace derivean::simulation::columnStratigraphy
