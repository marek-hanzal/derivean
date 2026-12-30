// Cohesive single-pass linear stratigraphic horizon advection accumulator (256 lines).
#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/CircularOrientationAccumulator.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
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
};

} // namespace derivean::simulation::columnStratigraphy::detail
