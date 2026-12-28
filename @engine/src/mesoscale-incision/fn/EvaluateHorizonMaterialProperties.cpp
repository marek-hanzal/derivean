#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"

#include "brittle-discontinuity/fn/EvaluateJointCleavageTensor.hpp"
#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::mesoscaleIncision {

namespace {

[[nodiscard]] std::array<double, solidConstituentSpeciesCount> extractStoredSpeciesMassesPerArea(
    const StratifiedHorizonDescriptor& horizon) noexcept {
    return std::array<double, solidConstituentSpeciesCount>{
        std::max(0.0, horizon.maficSilicateMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.fineClasticMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.evaporiteMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, horizon.surfaceIronMassPerAreaKilogramsPerSquareMeter),
    };
}

} // namespace

double computeStratifiedHorizonThicknessMeters(const StratifiedHorizonDescriptor& horizon) noexcept {
    const std::array<double, solidConstituentSpeciesCount> storedMasses = extractStoredSpeciesMassesPerArea(horizon);
    double solidVolumePerAreaMeters = 0.0;
    for (std::size_t speciesIndex = 0U; speciesIndex < solidConstituentSpeciesCount; ++speciesIndex) {
        const ConstituentMaterialPropertyRow& row = constituentMaterialPropertyTable[speciesIndex];
        const double mineralMassPerArea = storedMasses[speciesIndex] * row.massConversionFactorFromStoredSpecies;
        solidVolumePerAreaMeters += mineralMassPerArea / row.solidGrainDensityKilogramsPerCubicMeter;
    }
    const double clampedPorosity =
        std::clamp(static_cast<double>(horizon.porosityFraction), 0.0, maximumPhysicalPorosityFraction);
    return solidVolumePerAreaMeters / std::max(1.0 - clampedPorosity, 1.0e-3);
}

EvaluatedHorizonProperties evaluateStratifiedHorizonProperties(
    const StratifiedHorizonDescriptor& horizon, const glm::dvec3& beddingNormalUnit, const glm::dvec3& strikeUnit,
    double signedHorizontalConvergencePerSecond, double additionalBrittleDamageFraction,
    double additionalCementationFraction, double carrierFluidDensityKilogramsPerCubicMeter,
    double carrierFluidDynamicViscosityPascalSeconds, double surfaceGravityMetersPerSecondSquared) noexcept {
    const std::array<double, solidConstituentSpeciesCount> storedMasses = extractStoredSpeciesMassesPerArea(horizon);
    double totalMineralMassPerArea = 0.0;
    double totalSolidVolumePerArea = 0.0;
    double inverseGrainDiameterVolumeSum = 0.0;
    double erodibilityVolumeSum = 0.0;
    double competenceVolumeSum = 0.0;
    double cementSensitivityVolumeSum = 0.0;

    for (std::size_t speciesIndex = 0U; speciesIndex < solidConstituentSpeciesCount; ++speciesIndex) {
        const ConstituentMaterialPropertyRow& row = constituentMaterialPropertyTable[speciesIndex];
        const double mineralMassPerArea = storedMasses[speciesIndex] * row.massConversionFactorFromStoredSpecies;
        if (!(mineralMassPerArea > 0.0)) {
            continue;
        }
        const double speciesVolumePerArea = mineralMassPerArea / row.solidGrainDensityKilogramsPerCubicMeter;
        totalMineralMassPerArea += mineralMassPerArea;
        totalSolidVolumePerArea += speciesVolumePerArea;
        // Kozeny-Carman hydraulic specific surface area S_v = 6 / d_grain is strictly volume-fraction additive.
        inverseGrainDiameterVolumeSum += speciesVolumePerArea / row.characteristicGrainDiameterMeters;
        erodibilityVolumeSum += speciesVolumePerArea * row.intrinsicErodibilityFactor;
        competenceVolumeSum += speciesVolumePerArea * row.intrinsicCompetenceFraction;
        cementSensitivityVolumeSum += speciesVolumePerArea * row.cementationSensitivityFraction;
    }

    const double clampedPorosity =
        std::clamp(static_cast<double>(horizon.porosityFraction), 0.0, maximumPhysicalPorosityFraction);
    const double effectiveCementation =
        std::clamp(static_cast<double>(horizon.cementationFraction) + additionalCementationFraction, 0.0, 1.0);
    const double effectiveDamage =
        std::clamp(static_cast<double>(horizon.brittleDamageFraction) + additionalBrittleDamageFraction, 0.0, 1.0);
    const double fabricCoherence = std::clamp(static_cast<double>(horizon.fabricCoherenceFraction), 0.0, 1.0);

    const double thicknessMeters = totalSolidVolumePerArea / std::max(1.0 - clampedPorosity, 1.0e-3);
    const double solidBulkDensity = thicknessMeters > 1.0e-9 ? (totalMineralMassPerArea / thicknessMeters) : 2'650.0;
    const double inverseVolume = totalSolidVolumePerArea > 1.0e-12 ? (1.0 / totalSolidVolumePerArea) : 0.0;
    const double effectiveGrainDiameterMeters =
        inverseGrainDiameterVolumeSum > 0.0 ? (totalSolidVolumePerArea / inverseGrainDiameterVolumeSum) : 1.0e-4;
    const double baseErodibilityFactor = inverseVolume > 0.0 ? (erodibilityVolumeSum * inverseVolume) : 1.0;
    const double baseCompetence = inverseVolume > 0.0 ? (competenceVolumeSum * inverseVolume) : 0.5;
    const double cementSensitivity = inverseVolume > 0.0 ? (cementSensitivityVolumeSum * inverseVolume) : 0.5;

    const double cementFactor = (1.0 - cementSensitivity) + cementSensitivity * (0.30 + 0.70 * effectiveCementation);
    const double porosityWeakening = 1.0 - 0.55 * clampedPorosity;
    const double damageWeakening = 1.0 - 0.65 * effectiveDamage;
    const double effectiveCompetence =
        std::clamp(baseCompetence * cementFactor * porosityWeakening * damageWeakening, 0.05, 0.98);

    const double cementErodibilityFactor =
        (1.0 - cementSensitivity) + cementSensitivity * (2.60 - 1.95 * effectiveCementation);
    const double damageErodibilityFactor = 1.0 + 3.20 * effectiveDamage;
    const double porosityErodibilityFactor = 1.0 + 1.40 * clampedPorosity;
    const double streamPowerErodibilityPerYear = referenceStreamPowerErodibilityPerYear * baseErodibilityFactor *
                                                 cementErodibilityFactor * damageErodibilityFactor *
                                                 porosityErodibilityFactor;

    const double criticalHillslopeGradient =
        minimumCriticalHillslopeGradient +
        (maximumCriticalHillslopeGradient - minimumCriticalHillslopeGradient) * effectiveCompetence;
    const double hillslopeDiffusivitySquareMetersPerYear =
        maximumHillslopeDiffusivitySquareMetersPerYear -
        (maximumHillslopeDiffusivitySquareMetersPerYear - minimumHillslopeDiffusivitySquareMetersPerYear) *
            effectiveCompetence;

    // Kozeny-Carman porous matrix permeability k_matrix = (phi_eff^3 * d_grain^2) / (180 * (1 - phi_eff)^2)
    // (Carman 1937; Bear 1972; docs/credits.md).
    const double connectedPorosity =
        std::clamp(clampedPorosity * (1.0 - cementationPoreThroatOcclusionFactor * effectiveCementation), 0.0,
                   maximumPhysicalPorosityFraction);
    const double oneMinusPorosity = std::max(1.0 - connectedPorosity, 1.0e-3);
    const double matrixPermeabilitySquareMeters = (connectedPorosity * connectedPorosity * connectedPorosity *
                                                   effectiveGrainDiameterMeters * effectiveGrainDiameterMeters) /
                                                  (kozenyCarmanSphericalConstant * oneMinusPorosity * oneMinusPorosity);

    // Ladeira & Price (1981) joint cleavage tensor feeding Snow (1969) anisotropic cubic-law fracture permeability.
    const brittleDiscontinuity::JointCleavageTensor cleavageTensor = brittleDiscontinuity::evaluateJointCleavageTensor(
        std::max(thicknessMeters, 0.25), effectiveCompetence, effectiveDamage, fabricCoherence, beddingNormalUnit,
        strikeUnit, signedHorizontalConvergencePerSecond, 0.0);

    double horizontalFracturePermeability = 0.0;
    double verticalFracturePermeability = 0.0;
    if (effectiveDamage > 1.0e-6) {
        const double damageActivation = std::clamp(effectiveDamage / 0.05, 0.0, 1.0);
        const glm::dvec3 normalizedUp = glm::dot(beddingNormalUnit, beddingNormalUnit) > 1.0e-12
                                            ? glm::normalize(beddingNormalUnit)
                                            : glm::dvec3{0.0, 1.0, 0.0};
        const std::array<glm::dvec3, 3U> setNormals{
            cleavageTensor.primaryJointNormalUnit,
            cleavageTensor.secondaryJointNormalUnit,
            cleavageTensor.beddingPlaneNormalUnit,
        };
        const std::array<double, 3U> setSpacings{
            cleavageTensor.primaryJointSpacingMeters,
            cleavageTensor.secondaryJointSpacingMeters,
            cleavageTensor.beddingPartingSpacingMeters,
        };
        const std::array<double, 3U> setApertures{
            cleavageTensor.meanHydraulicApertureMeters,
            0.85 * cleavageTensor.meanHydraulicApertureMeters,
            0.65 * cleavageTensor.meanHydraulicApertureMeters,
        };
        // Snow (1969) Eqs. 5, 11-13: k_ij = sum_m (b_m^3 / (12 * S_m)) * (delta_ij - n_mi * n_mj).
        for (std::size_t setIndex = 0U; setIndex < 3U; ++setIndex) {
            const double apertureCubed = setApertures[setIndex] * setApertures[setIndex] * setApertures[setIndex];
            const double setConductance =
                damageActivation * apertureCubed / (snowCubicLawDenominator * std::max(setSpacings[setIndex], 1.0e-3));
            const double normalDotUp = glm::dot(setNormals[setIndex], normalizedUp);
            const double normalDotUpSquared = normalDotUp * normalDotUp;
            verticalFracturePermeability += setConductance * (1.0 - normalDotUpSquared);
            horizontalFracturePermeability += 0.5 * setConductance * (1.0 + normalDotUpSquared);
        }
    }

    const double effectiveHorizontalPermeability = matrixPermeabilitySquareMeters + horizontalFracturePermeability;
    const double effectiveVerticalPermeability = matrixPermeabilitySquareMeters + verticalFracturePermeability;
    const double mobilityFactorPerMeterSecond = (std::max(carrierFluidDensityKilogramsPerCubicMeter, 1.0) *
                                                 std::max(surfaceGravityMetersPerSecondSquared, 0.0)) /
                                                std::max(carrierFluidDynamicViscosityPascalSeconds, 1.0e-9);

    return EvaluatedHorizonProperties{
        .thicknessMeters = thicknessMeters,
        .solidBulkDensityKilogramsPerCubicMeter = solidBulkDensity,
        .effectivePorosityFraction = connectedPorosity,
        .effectiveGrainDiameterMeters = effectiveGrainDiameterMeters,
        .effectiveCementationFraction = effectiveCementation,
        .effectiveBrittleDamageFraction = effectiveDamage,
        .competenceFraction = effectiveCompetence,
        .streamPowerErodibilityPerYear = streamPowerErodibilityPerYear,
        .criticalHillslopeGradient = criticalHillslopeGradient,
        .hillslopeDiffusivitySquareMetersPerYear = hillslopeDiffusivitySquareMetersPerYear,
        .matrixPermeabilitySquareMeters = matrixPermeabilitySquareMeters,
        .horizontalFracturePermeabilitySquareMeters = horizontalFracturePermeability,
        .verticalFracturePermeabilitySquareMeters = verticalFracturePermeability,
        .effectiveHorizontalPermeabilitySquareMeters = effectiveHorizontalPermeability,
        .effectiveVerticalPermeabilitySquareMeters = effectiveVerticalPermeability,
        .horizontalHydraulicConductivityMetersPerSecond =
            effectiveHorizontalPermeability * mobilityFactorPerMeterSecond,
        .verticalHydraulicConductivityMetersPerSecond = effectiveVerticalPermeability * mobilityFactorPerMeterSecond,
        .jointCleavageTensor = cleavageTensor,
    };
}

} // namespace derivean::engine::mesoscaleIncision
