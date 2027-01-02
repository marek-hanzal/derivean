// Cohesive single-pass linear stratigraphic horizon advection accumulator (439 lines).
#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/CircularOrientationAccumulator.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/fn/PoreFluidSolutePartition.hpp"
#include "column-stratigraphy/fn/ScaledStratigraphicSlice.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::columnStratigraphy::detail {

// Single-pass linear accumulator for conservative horizontal advection into one horizon slot: preserves exact additive
// mass across all conserved fields, supports direct in-place pairwise merges without trigonometry or temporary unit
// structs, and defers normalization and circular-mean atan2 to one finalization per surviving output layer.
struct WorkingHorizonAccumulator {
    double maficSilicateMassPerArea = 0.0;
    double felsicSilicateMassPerArea = 0.0;
    double coarseClasticMassPerArea = 0.0;
    double fineClasticMassPerArea = 0.0;
    double carbonateCarbonDioxideMassPerArea = 0.0;
    double evaporiteMassPerArea = 0.0;
    double surfaceIronMassPerArea = 0.0;
    double poreFluidMassPerArea = 0.0;
    double dissolvedCarbonateSoluteMassPerArea = 0.0;
    double dissolvedSilicaAndIronSoluteMassPerArea = 0.0;
    double dissolvedHaliteSaltsSoluteMassPerArea = 0.0;

    double solidMassSum = 0.0;
    double solidVolumeSum = 0.0;
    double bulkThicknessSum = 0.0;
    double poreFluidWeightSum = 0.0;

    double cementationWeightedSum = 0.0;
    double brittleDamageWeightedSum = 0.0;
    double fabricCoherenceWeightedSum = 0.0;
    double depositionLocalizationWeightedSum = 0.0;
    double depositionTimeWeightedSum = 0.0;

    CircularOrientationAccumulator strikeOrientation{};
    CircularOrientationAccumulator transportAzimuthOrientation{};

    double dominantCausalMass = 0.0;
    double dominantLithologyMass = 0.0;

    float oldestDepositionTimeGigayears = 0.0F;
    float basalUnconformitySharpness = 0.0F;
    std::uint64_t causalHistoryEventIdentifier = 0U;
    HorizonDominantLithology dominantLithology = HorizonDominantLithology::Empty;
    bool hasOlderTime = false;
    bool preserveOlderProvenance = false;

    void reset() noexcept {
        *this = WorkingHorizonAccumulator{};
    }

    void addConservedMasses(double mafic, double felsic, double coarse, double fine, double carbonateCarbonDioxide,
                            double evaporite, double surfaceIron, double poreFluid, double dissolvedCarbonate,
                            double dissolvedSilica, double dissolvedHalite) noexcept {
        maficSilicateMassPerArea += mafic;
        felsicSilicateMassPerArea += felsic;
        coarseClasticMassPerArea += coarse;
        fineClasticMassPerArea += fine;
        carbonateCarbonDioxideMassPerArea += carbonateCarbonDioxide;
        evaporiteMassPerArea += evaporite;
        surfaceIronMassPerArea += surfaceIron;
        poreFluidMassPerArea += poreFluid;
        dissolvedCarbonateSoluteMassPerArea += dissolvedCarbonate;
        dissolvedSilicaAndIronSoluteMassPerArea += dissolvedSilica;
        dissolvedHaliteSaltsSoluteMassPerArea += dissolvedHalite;
    }

#if defined(__clang__) || defined(__GNUC__)
    [[gnu::always_inline]]
#endif
    void initializeFromScaledSlice(const ScaledStratigraphicSlice& slice,
                                   const StratigraphicLayerAdvectionReadPointers& layer,
                                   std::size_t sourceColumnIndex) noexcept {
        maficSilicateMassPerArea = slice.maficMassPerArea;
        felsicSilicateMassPerArea = slice.felsicMassPerArea;
        coarseClasticMassPerArea = slice.coarseClasticMassPerArea;
        fineClasticMassPerArea = slice.fineClasticMassPerArea;
        carbonateCarbonDioxideMassPerArea = slice.carbonateCarbonDioxideMassPerArea;
        evaporiteMassPerArea = slice.evaporiteMassPerArea;
        surfaceIronMassPerArea = slice.surfaceIronMassPerArea;
        poreFluidMassPerArea = slice.poreFluidMassPerArea;
        dissolvedCarbonateSoluteMassPerArea = slice.dissolvedCarbonateSoluteMassPerArea;
        dissolvedSilicaAndIronSoluteMassPerArea = slice.dissolvedSilicaAndIronSoluteMassPerArea;
        dissolvedHaliteSaltsSoluteMassPerArea = slice.dissolvedHaliteSaltsSoluteMassPerArea;

        solidVolumeSum = slice.solidGrainVolumePerAreaMeters;
        bulkThicknessSum = slice.bulkThicknessMeters;
        poreFluidWeightSum = slice.poreFluidMassPerArea > 0.0 ? slice.poreFluidMassPerArea : 0.0;
        basalUnconformitySharpness = std::clamp(layer.basalUnconformitySharpness[sourceColumnIndex], 0.0F, 1.0F);
        preserveOlderProvenance = false;

        const double solidMass = slice.solidBulkMassPerArea;
        if (solidMass > 0.0) {
            const float cementation = std::clamp(layer.cementationFraction[sourceColumnIndex], 0.0F, 1.0F);
            const float damage = std::clamp(layer.brittleDamageFraction[sourceColumnIndex], 0.0F, 1.0F);
            const float coherence = std::clamp(layer.fabricCoherenceFraction[sourceColumnIndex], 0.0F, 1.0F);
            const float localization = std::clamp(layer.depositionLocalizationFraction[sourceColumnIndex], 0.0F, 1.0F);
            const float depositionTime = std::max(0.0F, layer.depositionTimeGigayears[sourceColumnIndex]);
            solidMassSum = solidMass;
            cementationWeightedSum = solidMass * static_cast<double>(cementation);
            brittleDamageWeightedSum = solidMass * static_cast<double>(damage);
            fabricCoherenceWeightedSum = solidMass * static_cast<double>(coherence);
            depositionLocalizationWeightedSum = solidMass * static_cast<double>(localization);
            depositionTimeWeightedSum = solidMass * static_cast<double>(depositionTime);
            oldestDepositionTimeGigayears = depositionTime;
            hasOlderTime = true;
            dominantCausalMass = solidMass;
            causalHistoryEventIdentifier = layer.causalHistoryEventIdentifier[sourceColumnIndex];
            dominantLithologyMass = solidMass;
            dominantLithology = slice.dominantLithology;
            if (coherence > 0.0F) {
                strikeOrientation.initializeSingleSample(layer.fabricStrikeRadians[sourceColumnIndex], solidMass);
            } else {
                strikeOrientation.resetEmpty();
            }
            transportAzimuthOrientation.initializeSingleSample(layer.transportSourceAzimuthRadians[sourceColumnIndex],
                                                               solidMass);
        } else {
            solidMassSum = 0.0;
            cementationWeightedSum = 0.0;
            brittleDamageWeightedSum = 0.0;
            fabricCoherenceWeightedSum = 0.0;
            depositionLocalizationWeightedSum = 0.0;
            depositionTimeWeightedSum = 0.0;
            oldestDepositionTimeGigayears = 0.0F;
            hasOlderTime = false;
            dominantCausalMass = 0.0;
            causalHistoryEventIdentifier = 0U;
            dominantLithologyMass = 0.0;
            dominantLithology = HorizonDominantLithology::Empty;
            strikeOrientation.resetEmpty();
            transportAzimuthOrientation.resetEmpty();
        }
    }

#if defined(__clang__) || defined(__GNUC__)
    [[gnu::always_inline]]
#endif
    void accumulateScaledSlice(const ScaledStratigraphicSlice& slice,
                               const StratigraphicLayerAdvectionReadPointers& layer, std::size_t sourceColumnIndex,
                               bool setBasalUnconformity) noexcept {
        if (setBasalUnconformity && !(solidMassSum > 0.0) && !(poreFluidWeightSum > 0.0)) {
            basalUnconformitySharpness = std::clamp(layer.basalUnconformitySharpness[sourceColumnIndex], 0.0F, 1.0F);
        }
        addConservedMasses(slice.maficMassPerArea, slice.felsicMassPerArea, slice.coarseClasticMassPerArea,
                           slice.fineClasticMassPerArea, slice.carbonateCarbonDioxideMassPerArea,
                           slice.evaporiteMassPerArea, slice.surfaceIronMassPerArea, slice.poreFluidMassPerArea,
                           slice.dissolvedCarbonateSoluteMassPerArea, slice.dissolvedSilicaAndIronSoluteMassPerArea,
                           slice.dissolvedHaliteSaltsSoluteMassPerArea);
        if (slice.poreFluidMassPerArea > 0.0) {
            poreFluidWeightSum += slice.poreFluidMassPerArea;
        }
        solidVolumeSum += slice.solidGrainVolumePerAreaMeters;
        bulkThicknessSum += slice.bulkThicknessMeters;
        const double solidMass = slice.solidBulkMassPerArea;
        if (!(solidMass > 0.0)) {
            return;
        }
        const float cementation = std::clamp(layer.cementationFraction[sourceColumnIndex], 0.0F, 1.0F);
        const float damage = std::clamp(layer.brittleDamageFraction[sourceColumnIndex], 0.0F, 1.0F);
        const float coherence = std::clamp(layer.fabricCoherenceFraction[sourceColumnIndex], 0.0F, 1.0F);
        const float localization = std::clamp(layer.depositionLocalizationFraction[sourceColumnIndex], 0.0F, 1.0F);
        const float depositionTime = std::max(0.0F, layer.depositionTimeGigayears[sourceColumnIndex]);
        solidMassSum += solidMass;
        cementationWeightedSum += solidMass * static_cast<double>(cementation);
        brittleDamageWeightedSum += solidMass * static_cast<double>(damage);
        fabricCoherenceWeightedSum += solidMass * static_cast<double>(coherence);
        depositionLocalizationWeightedSum += solidMass * static_cast<double>(localization);
        depositionTimeWeightedSum += solidMass * static_cast<double>(depositionTime);
        if (!hasOlderTime) {
            oldestDepositionTimeGigayears = depositionTime;
            hasOlderTime = true;
        }
        if (solidMass > dominantCausalMass) {
            dominantCausalMass = solidMass;
            causalHistoryEventIdentifier = layer.causalHistoryEventIdentifier[sourceColumnIndex];
        }
        if (solidMass > dominantLithologyMass) {
            dominantLithologyMass = solidMass;
            dominantLithology = slice.dominantLithology;
        }
        if (coherence > 0.0F) {
            strikeOrientation.accumulate(2.0, layer.fabricStrikeRadians[sourceColumnIndex], solidMass);
        }
        transportAzimuthOrientation.accumulate(1.0, layer.transportSourceAzimuthRadians[sourceColumnIndex], solidMass);
    }

    [[nodiscard]] bool isCrystallineDominated() const noexcept {
        if (!(coarseClasticMassPerArea > 0.0) && !(fineClasticMassPerArea > 0.0) &&
            !(carbonateCarbonDioxideMassPerArea > 0.0) && !(evaporiteMassPerArea > 0.0)) {
            return true;
        }
        if (!(solidMassSum > 0.0)) {
            return false;
        }
        const double sedimentMass =
            coarseClasticMassPerArea + fineClasticMassPerArea +
            carbonateCarbonDioxideMassPerArea * stoichiometricCarbonateMassPerCarbonDioxideMass + evaporiteMassPerArea;
        return sedimentMass <= crystallineDominatedMaximumSedimentMassFraction * solidMassSum;
    }

    [[nodiscard]] HorizonDominantLithology evaluateDominantLithology() const noexcept {
        const double silicate = maficSilicateMassPerArea + felsicSilicateMassPerArea;
        const double coarse = std::min(coarseClasticMassPerArea, silicate);
        const double fine = std::min(fineClasticMassPerArea, std::max(0.0, silicate - coarse));
        const double carbonateRock =
            carbonateCarbonDioxideMassPerArea * stoichiometricCarbonateMassPerCarbonDioxideMass;
        return classifyDominantLithologyFromMasses(maficSilicateMassPerArea, felsicSilicateMassPerArea, coarse, fine,
                                                   carbonateRock, evaporiteMassPerArea, surfaceIronMassPerArea);
    }

    [[nodiscard]] WorkingHorizonMergeKey evaluateMergeKey() const noexcept {
        WorkingHorizonMergeKey key{};
        key.isCrystalline = isCrystallineDominated();
        key.dominantLithology = evaluateDominantLithology();
        if (bulkThicknessSum > 0.0 && solidVolumeSum > 0.0) {
            key.porosityFraction =
                static_cast<float>(std::clamp(1.0 - (solidVolumeSum / bulkThicknessSum), 0.0,
                                              static_cast<double>(maximumStratigraphicPorosityFraction)));
        }
        if (solidMassSum > 0.0) {
            key.cementationFraction = std::clamp(static_cast<float>(cementationWeightedSum / solidMassSum), 0.0F, 1.0F);
        }
        key.basalUnconformitySharpness = std::clamp(basalUnconformitySharpness, 0.0F, 1.0F);
        return key;
    }

    void mergeFrom(const WorkingHorizonAccumulator& upper, bool preserveOlderProvenanceMerge) noexcept {
        addConservedMasses(
            upper.maficSilicateMassPerArea, upper.felsicSilicateMassPerArea, upper.coarseClasticMassPerArea,
            upper.fineClasticMassPerArea, upper.carbonateCarbonDioxideMassPerArea, upper.evaporiteMassPerArea,
            upper.surfaceIronMassPerArea, upper.poreFluidMassPerArea, upper.dissolvedCarbonateSoluteMassPerArea,
            upper.dissolvedSilicaAndIronSoluteMassPerArea, upper.dissolvedHaliteSaltsSoluteMassPerArea);
        solidVolumeSum += upper.solidVolumeSum;
        bulkThicknessSum += upper.bulkThicknessSum;
        poreFluidWeightSum += upper.poreFluidWeightSum;
        if (!(upper.solidMassSum > 0.0)) {
            return;
        }
        const double lowerSolidMass = solidMassSum;
        if (preserveOlderProvenanceMerge) {
            if (lowerSolidMass > 0.0) {
                oldestDepositionTimeGigayears = preserveOlderProvenance
                                                    ? oldestDepositionTimeGigayears
                                                    : static_cast<float>(depositionTimeWeightedSum / lowerSolidMass);
            } else {
                oldestDepositionTimeGigayears =
                    upper.preserveOlderProvenance
                        ? upper.oldestDepositionTimeGigayears
                        : static_cast<float>(upper.depositionTimeWeightedSum / upper.solidMassSum);
                hasOlderTime = true;
            }
            preserveOlderProvenance = true;
        } else if (!hasOlderTime && upper.hasOlderTime) {
            oldestDepositionTimeGigayears = upper.oldestDepositionTimeGigayears;
            hasOlderTime = true;
        }
        if (upper.solidMassSum > lowerSolidMass) {
            causalHistoryEventIdentifier = upper.causalHistoryEventIdentifier;
        }
        dominantCausalMass = std::max({dominantCausalMass, lowerSolidMass, upper.solidMassSum});
        solidMassSum = lowerSolidMass + upper.solidMassSum;
        cementationWeightedSum += upper.cementationWeightedSum;
        brittleDamageWeightedSum += upper.brittleDamageWeightedSum;
        fabricCoherenceWeightedSum += upper.fabricCoherenceWeightedSum;
        depositionLocalizationWeightedSum += upper.depositionLocalizationWeightedSum;
        depositionTimeWeightedSum += upper.depositionTimeWeightedSum;
        strikeOrientation.mergeFrom(2.0, upper.strikeOrientation);
        transportAzimuthOrientation.mergeFrom(1.0, upper.transportAzimuthOrientation);
        dominantLithology = evaluateDominantLithology();
        dominantLithologyMass = solidMassSum;
    }

    [[nodiscard]] StratigraphicHorizonUnit finalizeUnit() const noexcept {
        StratigraphicHorizonUnit result{};
        result.maficSilicateMassPerAreaKilogramsPerSquareMeter = maficSilicateMassPerArea;
        result.felsicSilicateMassPerAreaKilogramsPerSquareMeter = felsicSilicateMassPerArea;
        result.coarseClasticMassPerAreaKilogramsPerSquareMeter = coarseClasticMassPerArea;
        result.fineClasticMassPerAreaKilogramsPerSquareMeter = fineClasticMassPerArea;
        result.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = carbonateCarbonDioxideMassPerArea;
        result.evaporiteMassPerAreaKilogramsPerSquareMeter = evaporiteMassPerArea;
        result.surfaceIronMassPerAreaKilogramsPerSquareMeter = surfaceIronMassPerArea;
        result.poreFluidMassPerAreaKilogramsPerSquareMeter = poreFluidMassPerArea;
        result.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = dissolvedCarbonateSoluteMassPerArea;
        result.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = dissolvedSilicaAndIronSoluteMassPerArea;
        result.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = dissolvedHaliteSaltsSoluteMassPerArea;
        if (bulkThicknessSum > 0.0 && solidVolumeSum > 0.0) {
            result.porosityFraction =
                static_cast<float>(std::clamp(1.0 - (solidVolumeSum / bulkThicknessSum), 0.0,
                                              static_cast<double>(maximumStratigraphicPorosityFraction)));
        }
        if (solidMassSum > 0.0) {
            // Avoid 1.0 / subnormal -> +inf causing 0.0 * +inf == NaN on trace subnormal advected horizon remainders.
            const bool normalSolidMass = solidMassSum >= std::numeric_limits<double>::min();
            const double inverseSolidMass = normalSolidMass ? (1.0 / solidMassSum) : 0.0;
            const auto normalizeWeighted = [&](double weightedSum) noexcept {
                return static_cast<float>(normalSolidMass ? (weightedSum * inverseSolidMass)
                                                          : (weightedSum / solidMassSum));
            };
            result.cementationFraction = normalizeWeighted(cementationWeightedSum);
            result.brittleDamageFraction = normalizeWeighted(brittleDamageWeightedSum);
            result.fabricCoherenceFraction = normalizeWeighted(fabricCoherenceWeightedSum);
            result.depositionLocalizationFraction = normalizeWeighted(depositionLocalizationWeightedSum);
            result.depositionTimeGigayears =
                preserveOlderProvenance ? oldestDepositionTimeGigayears : normalizeWeighted(depositionTimeWeightedSum);
            result.causalHistoryEventIdentifier = causalHistoryEventIdentifier;
            result.fabricStrikeRadians = strikeOrientation.finalizeAngleRadians(0.5);
            result.transportSourceAzimuthRadians = transportAzimuthOrientation.finalizeAngleRadians(1.0);
        } else {
            result.cementationFraction = 1.0F;
        }
        result.basalUnconformitySharpness = basalUnconformitySharpness;
        clampStratigraphicHorizonUnitInPlace(result);
        return result;
    }

    // Finalizes and sanitizes pore fluid directly into destination layer arrays without building a temporary 160-byte
    // StratigraphicHorizonUnit or running redundant legacy solute-fraction divisions.
    [[nodiscard]] bool finalizeAndWriteDirectlyToLayerPointers(
        const StratigraphicLayerAdvectionWritePointers& destinationLayer, std::size_t columnIndex,
        ColumnAdvectionStratigraphyOutput& output) const noexcept {
        const double mafic = std::max(0.0, maficSilicateMassPerArea);
        const double felsic = std::max(0.0, felsicSilicateMassPerArea);
        const double totalSilicate = mafic + felsic;
        double coarse = std::max(0.0, coarseClasticMassPerArea);
        double fine = std::max(0.0, fineClasticMassPerArea);
        const double totalClastic = coarse + fine;
        if (totalClastic > totalSilicate) {
            if (totalSilicate > 0.0) {
                const double scale = totalSilicate / totalClastic;
                coarse = std::min(totalSilicate, coarse * scale);
                fine = std::max(0.0, std::min(fine * scale, totalSilicate - coarse));
            } else {
                coarse = 0.0;
                fine = 0.0;
            }
        }
        const double carbonateCarbonDioxide = std::max(0.0, carbonateCarbonDioxideMassPerArea);
        const double evaporite = std::max(0.0, evaporiteMassPerArea);
        const double surfaceIron = std::max(0.0, surfaceIronMassPerArea);
        double poreFluid = std::max(0.0, poreFluidMassPerArea);
        double dissolvedCarbonate = std::max(0.0, dissolvedCarbonateSoluteMassPerArea);
        double dissolvedSilica = std::max(0.0, dissolvedSilicaAndIronSoluteMassPerArea);
        double dissolvedHalite = std::max(0.0, dissolvedHaliteSaltsSoluteMassPerArea);

        if ((poreFluid > 0.0 && poreFluid < minimumNormalPoreFluidMassPerAreaKilogramsPerSquareMeter) ||
            dissolvedCarbonate > 0.0 || dissolvedSilica > 0.0 || dissolvedHalite > 0.0) {
            const PoreFluidSolutePartitionResult sanitized = partitionPoreFluidAndSolutesByRetainedFluid(
                poreFluid, dissolvedCarbonate, dissolvedSilica, dissolvedHalite, poreFluid);
            output.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter +=
                sanitized.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter;
            output.subductedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +=
                sanitized.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
            output.subductedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
                sanitized.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
            output.subductedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
                sanitized.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
            poreFluid = sanitized.retainedPoreFluidMassPerAreaKilogramsPerSquareMeter;
            dissolvedCarbonate = sanitized.retainedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
            dissolvedSilica = sanitized.retainedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
            dissolvedHalite = sanitized.retainedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
        }

        const double totalSolidMass = totalSilicate +
                                      carbonateCarbonDioxide * stoichiometricCarbonateMassPerCarbonDioxideMass +
                                      evaporite + surfaceIron;
        const double totalMass = totalSolidMass + poreFluid + dissolvedCarbonate + dissolvedSilica + dissolvedHalite;
        if (!(totalMass > 0.0)) {
            return false;
        }

        float porosity = 0.0F;
        if (bulkThicknessSum > 0.0 && solidVolumeSum > 0.0) {
            porosity = static_cast<float>(std::clamp(1.0 - (solidVolumeSum / bulkThicknessSum), 0.0,
                                                     static_cast<double>(maximumStratigraphicPorosityFraction)));
        }
        float cementation = 1.0F;
        float damage = 0.0F;
        float coherence = 0.0F;
        float localization = 0.0F;
        float depositionTime = 0.0F;
        float fabricStrike = 0.0F;
        float transportAzimuth = 0.0F;
        std::uint64_t eventIdentifier = 0U;
        if (solidMassSum > 0.0) {
            const bool normalSolidMass = solidMassSum >= std::numeric_limits<double>::min();
            const double inverseSolidMass = normalSolidMass ? (1.0 / solidMassSum) : 0.0;
            const auto normalizeWeighted = [&](double weightedSum) noexcept {
                return static_cast<float>(normalSolidMass ? (weightedSum * inverseSolidMass)
                                                          : (weightedSum / solidMassSum));
            };
            cementation = std::clamp(normalizeWeighted(cementationWeightedSum), 0.0F, 1.0F);
            damage = std::clamp(normalizeWeighted(brittleDamageWeightedSum), 0.0F, 1.0F);
            coherence = std::clamp(normalizeWeighted(fabricCoherenceWeightedSum), 0.0F, 1.0F);
            localization = std::clamp(normalizeWeighted(depositionLocalizationWeightedSum), 0.0F, 1.0F);
            depositionTime = std::max(0.0F, preserveOlderProvenance ? oldestDepositionTimeGigayears
                                                                    : normalizeWeighted(depositionTimeWeightedSum));
            eventIdentifier = causalHistoryEventIdentifier;
            fabricStrike = strikeOrientation.finalizeAngleRadians(0.5);
            transportAzimuth = transportAzimuthOrientation.finalizeAngleRadians(1.0);
        }

        destinationLayer.maficMassPerArea[columnIndex] = mafic;
        destinationLayer.felsicMassPerArea[columnIndex] = felsic;
        destinationLayer.coarseClasticMassPerArea[columnIndex] = coarse;
        destinationLayer.fineClasticMassPerArea[columnIndex] = fine;
        destinationLayer.carbonateCarbonDioxideMassPerArea[columnIndex] = carbonateCarbonDioxide;
        destinationLayer.evaporiteMassPerArea[columnIndex] = evaporite;
        destinationLayer.surfaceIronMassPerArea[columnIndex] = surfaceIron;
        destinationLayer.poreFluidMassPerArea[columnIndex] = poreFluid;
        destinationLayer.dissolvedCarbonateSoluteMassPerArea[columnIndex] = dissolvedCarbonate;
        destinationLayer.dissolvedSilicaAndIronSoluteMassPerArea[columnIndex] = dissolvedSilica;
        destinationLayer.dissolvedHaliteSaltsSoluteMassPerArea[columnIndex] = dissolvedHalite;
        destinationLayer.porosityFraction[columnIndex] = porosity;
        destinationLayer.cementationFraction[columnIndex] = cementation;
        destinationLayer.brittleDamageFraction[columnIndex] = damage;
        destinationLayer.fabricCoherenceFraction[columnIndex] = coherence;
        destinationLayer.fabricStrikeRadians[columnIndex] = fabricStrike;
        destinationLayer.depositionLocalizationFraction[columnIndex] = localization;
        destinationLayer.transportSourceAzimuthRadians[columnIndex] = transportAzimuth;
        destinationLayer.basalUnconformitySharpness[columnIndex] = std::clamp(basalUnconformitySharpness, 0.0F, 1.0F);
        destinationLayer.depositionTimeGigayears[columnIndex] = depositionTime;
        destinationLayer.causalHistoryEventIdentifier[columnIndex] = eventIdentifier;
        return true;
    }
};

} // namespace derivean::simulation::columnStratigraphy::detail
