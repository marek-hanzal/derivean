#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy::detail {

// Single-pass linear accumulator for conservative horizontal advection into one horizon slot: preserves exact additive
// mass across all 8 conserved fields while deferring normalization and circular-mean trigonometry to one finalization.
struct WorkingHorizonAccumulator {
    double maficSilicateMassPerArea = 0.0;
    double felsicSilicateMassPerArea = 0.0;
    double coarseClasticMassPerArea = 0.0;
    double fineClasticMassPerArea = 0.0;
    double carbonateCarbonDioxideMassPerArea = 0.0;
    double evaporiteMassPerArea = 0.0;
    double surfaceIronMassPerArea = 0.0;
    double poreFluidMassPerArea = 0.0;

    double solidMassSum = 0.0;
    double solidVolumeSum = 0.0;
    double bulkThicknessSum = 0.0;
    double poreFluidWeightSum = 0.0;

    double dissolvedCarbonateWeightedSum = 0.0;
    double dissolvedSilicaIronWeightedSum = 0.0;
    double dissolvedHaliteWeightedSum = 0.0;

    double cementationWeightedSum = 0.0;
    double brittleDamageWeightedSum = 0.0;
    double fabricCoherenceWeightedSum = 0.0;
    double depositionLocalizationWeightedSum = 0.0;
    double depositionTimeWeightedSum = 0.0;

    double strikeCosineWeightedSum = 0.0;
    double strikeSineWeightedSum = 0.0;
    double azimuthCosineWeightedSum = 0.0;
    double azimuthSineWeightedSum = 0.0;

    double strikeReferenceWeight = 0.0;
    double azimuthReferenceWeight = 0.0;
    double dominantCausalMass = 0.0;
    double dominantLithologyMass = 0.0;

    float firstStrikeRadians = 0.0F;
    float firstAzimuthRadians = 0.0F;
    float oldestDepositionTimeGigayears = 0.0F;
    float basalUnconformitySharpness = 0.0F;
    std::uint64_t causalHistoryEventIdentifier = 0U;
    HorizonDominantLithology dominantLithology = HorizonDominantLithology::Empty;
    bool hasStrikeSample = false;
    bool strikeMixed = false;
    bool hasAzimuthSample = false;
    bool azimuthMixed = false;
    bool hasOlderTime = false;
    bool preserveOlderProvenance = false;

    void reset() noexcept {
        *this = WorkingHorizonAccumulator{};
    }

    void accumulateUnit(const StratigraphicHorizonUnit& unit, const HorizonMassAndThicknessSummary& summary,
                        bool setBasalUnconformity) noexcept {
        if (setBasalUnconformity && !(solidMassSum > 0.0) && !(poreFluidWeightSum > 0.0)) {
            basalUnconformitySharpness = unit.basalUnconformitySharpness;
        }
        maficSilicateMassPerArea += unit.maficSilicateMassPerAreaKilogramsPerSquareMeter;
        felsicSilicateMassPerArea += unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
        coarseClasticMassPerArea += unit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
        fineClasticMassPerArea += unit.fineClasticMassPerAreaKilogramsPerSquareMeter;
        carbonateCarbonDioxideMassPerArea += unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
        evaporiteMassPerArea += unit.evaporiteMassPerAreaKilogramsPerSquareMeter;
        surfaceIronMassPerArea += unit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
        poreFluidMassPerArea += unit.poreFluidMassPerAreaKilogramsPerSquareMeter;

        const double fluid = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
        if (fluid > 0.0) {
            poreFluidWeightSum += fluid;
            dissolvedCarbonateWeightedSum += fluid * static_cast<double>(unit.dissolvedCarbonateSoluteFraction);
            dissolvedSilicaIronWeightedSum += fluid * static_cast<double>(unit.dissolvedSilicaAndIronSoluteFraction);
            dissolvedHaliteWeightedSum += fluid * static_cast<double>(unit.dissolvedHaliteSaltsSoluteFraction);
        }

        solidVolumeSum += summary.solidGrainVolumePerAreaMeters;
        bulkThicknessSum += summary.bulkThicknessMeters;

        const double solidMass = summary.solidBulkMassPerAreaKilogramsPerSquareMeter;
        if (!(solidMass > 0.0)) {
            return;
        }
        solidMassSum += solidMass;
        cementationWeightedSum += solidMass * static_cast<double>(unit.cementationFraction);
        brittleDamageWeightedSum += solidMass * static_cast<double>(unit.brittleDamageFraction);
        fabricCoherenceWeightedSum += solidMass * static_cast<double>(unit.fabricCoherenceFraction);
        depositionLocalizationWeightedSum += solidMass * static_cast<double>(unit.depositionLocalizationFraction);
        depositionTimeWeightedSum += solidMass * static_cast<double>(unit.depositionTimeGigayears);

        if (!hasOlderTime) {
            oldestDepositionTimeGigayears = unit.depositionTimeGigayears;
            hasOlderTime = true;
        }
        if (solidMass > dominantCausalMass) {
            dominantCausalMass = solidMass;
            causalHistoryEventIdentifier = unit.causalHistoryEventIdentifier;
        }
        if (solidMass > dominantLithologyMass) {
            dominantLithologyMass = solidMass;
            dominantLithology = summary.dominantLithology;
        }

        if (unit.fabricCoherenceFraction > 0.0F) {
            if (!hasStrikeSample) {
                hasStrikeSample = true;
                firstStrikeRadians = unit.fabricStrikeRadians;
                strikeReferenceWeight = solidMass;
            } else if (!strikeMixed && unit.fabricStrikeRadians == firstStrikeRadians) {
                strikeReferenceWeight += solidMass;
            } else {
                if (!strikeMixed) {
                    strikeMixed = true;
                    const double doubleFirst = 2.0 * static_cast<double>(firstStrikeRadians);
                    strikeCosineWeightedSum = strikeReferenceWeight * std::cos(doubleFirst);
                    strikeSineWeightedSum = strikeReferenceWeight * std::sin(doubleFirst);
                }
                const double doubleCurrent = 2.0 * static_cast<double>(unit.fabricStrikeRadians);
                strikeCosineWeightedSum += solidMass * std::cos(doubleCurrent);
                strikeSineWeightedSum += solidMass * std::sin(doubleCurrent);
            }
        }

        if (!hasAzimuthSample) {
            hasAzimuthSample = true;
            firstAzimuthRadians = unit.transportSourceAzimuthRadians;
            azimuthReferenceWeight = solidMass;
        } else if (!azimuthMixed && unit.transportSourceAzimuthRadians == firstAzimuthRadians) {
            azimuthReferenceWeight += solidMass;
        } else {
            if (!azimuthMixed) {
                azimuthMixed = true;
                const double firstAngle = static_cast<double>(firstAzimuthRadians);
                azimuthCosineWeightedSum = azimuthReferenceWeight * std::cos(firstAngle);
                azimuthSineWeightedSum = azimuthReferenceWeight * std::sin(firstAngle);
            }
            const double currentAngle = static_cast<double>(unit.transportSourceAzimuthRadians);
            azimuthCosineWeightedSum += solidMass * std::cos(currentAngle);
            azimuthSineWeightedSum += solidMass * std::sin(currentAngle);
        }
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

        if (poreFluidWeightSum > 0.0) {
            result.dissolvedCarbonateSoluteFraction =
                static_cast<float>(dissolvedCarbonateWeightedSum / poreFluidWeightSum);
            result.dissolvedSilicaAndIronSoluteFraction =
                static_cast<float>(dissolvedSilicaIronWeightedSum / poreFluidWeightSum);
            result.dissolvedHaliteSaltsSoluteFraction =
                static_cast<float>(dissolvedHaliteWeightedSum / poreFluidWeightSum);
        }

        if (bulkThicknessSum > 0.0 && solidVolumeSum > 0.0) {
            const double combinedPorosity = std::clamp(1.0 - (solidVolumeSum / bulkThicknessSum), 0.0,
                                                       static_cast<double>(maximumStratigraphicPorosityFraction));
            result.porosityFraction = static_cast<float>(combinedPorosity);
        }

        if (solidMassSum > 0.0) {
            result.cementationFraction = static_cast<float>(cementationWeightedSum / solidMassSum);
            result.brittleDamageFraction = static_cast<float>(brittleDamageWeightedSum / solidMassSum);
            result.fabricCoherenceFraction = static_cast<float>(fabricCoherenceWeightedSum / solidMassSum);
            result.depositionLocalizationFraction =
                static_cast<float>(depositionLocalizationWeightedSum / solidMassSum);
            result.depositionTimeGigayears = preserveOlderProvenance
                                                 ? oldestDepositionTimeGigayears
                                                 : static_cast<float>(depositionTimeWeightedSum / solidMassSum);
            result.causalHistoryEventIdentifier = causalHistoryEventIdentifier;
            if (hasStrikeSample) {
                result.fabricStrikeRadians =
                    strikeMixed ? static_cast<float>(0.5 * std::atan2(strikeSineWeightedSum, strikeCosineWeightedSum))
                                : firstStrikeRadians;
            }
            if (hasAzimuthSample) {
                result.transportSourceAzimuthRadians =
                    azimuthMixed ? static_cast<float>(std::atan2(azimuthSineWeightedSum, azimuthCosineWeightedSum))
                                 : firstAzimuthRadians;
            }
        } else {
            result.cementationFraction = 1.0F;
        }
        result.basalUnconformitySharpness = basalUnconformitySharpness;
        clampStratigraphicHorizonUnitInPlace(result);
        return result;
    }
};

} // namespace derivean::simulation::columnStratigraphy::detail
