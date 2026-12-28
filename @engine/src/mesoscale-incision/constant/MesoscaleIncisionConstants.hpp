#pragma once

#include "mesoscale-incision/schema/ConstituentMaterialPropertyRow.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::mesoscaleIncision {

// Mesoscale tile spatial discretization (~16 m node spacing, ~8.2 km core + causal apron).
inline constexpr double mesoscaleReferenceNodeSpacingMeters = 16.0;
inline constexpr std::uint32_t mesoscaleDefaultCoreSideCells = 512U;
inline constexpr std::uint32_t mesoscaleDefaultApronCells = 32U;
inline constexpr std::uint32_t maximumStratigraphicHorizonsPerColumn = 16U;
inline constexpr std::size_t solidConstituentSpeciesCount = 7U;
inline constexpr double julianYearDurationSeconds = 31'557'600.0;

// Stoichiometric CaCO3 / CO2 molar mass ratio (Morse & Mackenzie 1990, Elsevier; docs/credits.md).
inline constexpr double carbonateMineralMassPerCarbonDioxideMass = 100.0869 / 44.0095;

// 100% data-driven constitutive table indexed identically to StratifiedHorizonDescriptor's 7 solid species:
// [0] maficSilicate, [1] felsicSilicate, [2] coarseClastic, [3] fineClastic,
// [4] carbonateCarbonDioxide, [5] evaporite, [6] surfaceIron.
inline constexpr std::array<ConstituentMaterialPropertyRow, solidConstituentSpeciesCount>
    constituentMaterialPropertyTable{{
        // [0] Mafic silicate solid matrix
        ConstituentMaterialPropertyRow{
            .solidGrainDensityKilogramsPerCubicMeter = 2'950.0,
            .massConversionFactorFromStoredSpecies = 1.0,
            .characteristicGrainDiameterMeters = 2.0e-5,
            .intrinsicErodibilityFactor = 0.58,
            .intrinsicCompetenceFraction = 0.84,
            .cementationSensitivityFraction = 0.25,
        },
        // [1] Felsic silicate solid matrix
        ConstituentMaterialPropertyRow{
            .solidGrainDensityKilogramsPerCubicMeter = 2'680.0,
            .massConversionFactorFromStoredSpecies = 1.0,
            .characteristicGrainDiameterMeters = 2.5e-5,
            .intrinsicErodibilityFactor = 0.44,
            .intrinsicCompetenceFraction = 0.90,
            .cementationSensitivityFraction = 0.20,
        },
        // [2] Coarse clastic granular solid matrix
        ConstituentMaterialPropertyRow{
            .solidGrainDensityKilogramsPerCubicMeter = 2'650.0,
            .massConversionFactorFromStoredSpecies = 1.0,
            .characteristicGrainDiameterMeters = 3.5e-4,
            .intrinsicErodibilityFactor = 0.95,
            .intrinsicCompetenceFraction = 0.76,
            .cementationSensitivityFraction = 0.85,
        },
        // [3] Fine clastic laminar solid matrix
        ConstituentMaterialPropertyRow{
            .solidGrainDensityKilogramsPerCubicMeter = 2'600.0,
            .massConversionFactorFromStoredSpecies = 1.0,
            .characteristicGrainDiameterMeters = 4.0e-6,
            .intrinsicErodibilityFactor = 2.40,
            .intrinsicCompetenceFraction = 0.24,
            .cementationSensitivityFraction = 0.65,
        },
        // [4] Carbonate solid matrix stored as conserved CO2 mass per area
        ConstituentMaterialPropertyRow{
            .solidGrainDensityKilogramsPerCubicMeter = 2'710.0,
            .massConversionFactorFromStoredSpecies = carbonateMineralMassPerCarbonDioxideMass,
            .characteristicGrainDiameterMeters = 6.0e-5,
            .intrinsicErodibilityFactor = 0.88,
            .intrinsicCompetenceFraction = 0.72,
            .cementationSensitivityFraction = 0.70,
        },
        // [5] Evaporite solid matrix
        ConstituentMaterialPropertyRow{
            .solidGrainDensityKilogramsPerCubicMeter = 2'160.0,
            .massConversionFactorFromStoredSpecies = 1.0,
            .characteristicGrainDiameterMeters = 1.5e-5,
            .intrinsicErodibilityFactor = 3.20,
            .intrinsicCompetenceFraction = 0.16,
            .cementationSensitivityFraction = 0.50,
        },
        // [6] Surface iron oxide / ferruginous solid matrix
        ConstituentMaterialPropertyRow{
            .solidGrainDensityKilogramsPerCubicMeter = 5'240.0,
            .massConversionFactorFromStoredSpecies = 1.0,
            .characteristicGrainDiameterMeters = 8.0e-5,
            .intrinsicErodibilityFactor = 0.52,
            .intrinsicCompetenceFraction = 0.82,
            .cementationSensitivityFraction = 0.40,
        },
    }};

// Porous matrix and parallel-plate fracture permeability constants
// (Carman 1937; Bear 1972; Snow 1969, Water Resour. Res. 5(6):1273-1289, DOI 10.1029/WR005I006P01273).
inline constexpr double kozenyCarmanSphericalConstant = 180.0;
inline constexpr double snowCubicLawDenominator = 12.0;
inline constexpr double maximumPhysicalPorosityFraction = 0.75;
inline constexpr double cementationPoreThroatOcclusionFactor = 0.70;
inline constexpr double defaultCarrierFluidDensityKilogramsPerCubicMeter = 1'000.0;
inline constexpr double defaultCarrierFluidDynamicViscosityPascalSeconds = 1.0e-3;
inline constexpr double defaultSurfaceGravityMetersPerSecondSquared = 9.80665;
inline constexpr double defaultRechargeInfiltrationFraction = 0.35;
inline constexpr double sealingHorizonPermeabilityRatioThreshold = 0.05;
inline constexpr double minimumActivePermeableConductivityMetersPerSecond = 1.0e-8;
inline constexpr double maximumShallowPhreaticDepthMeters = 400.0;
inline constexpr double fractureOverburdenClosureDepthMeters = 220.0;
inline constexpr double minimumFluidHeadConvergenceToleranceMeters = 1.0e-8;
inline constexpr std::uint32_t maximumSubsurfaceOuterPicardIterations = 32U;
inline constexpr std::uint32_t subsurfaceInnerRelaxationSweepsPerPicard = 64U;
inline constexpr double subsurfaceSuccessiveOverRelaxationFactor = 1.55;

// Stratified implicit stream-power incision, glacial abrasion, alluvial deposition, Roering (1999) nonlinear
// hillslope transport, and seepage-face basal sapping (Braun & Willett 2013; Yuan et al. 2019; Roering et al. 1999).
inline constexpr std::uint32_t defaultMesoscaleEvolutionSteps = 12U;
inline constexpr double defaultMesoscaleStepDurationYears = 25'000.0;
inline constexpr double referenceStreamPowerErodibilityPerYear = 4.5e-5;
inline constexpr double streamPowerDischargeExponent = 0.5;
inline constexpr double multipleFlowDirectionSlopeExponent = 1.25;
inline constexpr double minimumRoutingSpillIncrementMeters = 1.0e-4;
inline constexpr double referenceRunoffDischargeRateMetersPerSecond = 2.5e-8;
inline constexpr double glacialAbrasionErodibilityMultiplier = 5.0;
inline constexpr double maximumAlluviumErodibilityMultiplier = 2.6;
inline constexpr double maximumSeepageSappingErodibilityBoost = 3.5;
inline constexpr double referenceSeepageSappingFluxCubicMetersPerSecond = 1.0e-4;
inline constexpr double maximumVegetationIncisionAttenuation = 0.45;
inline constexpr double sedimentTransportCapacityFactor = 1.8e-4;
inline constexpr double alluvialDepositionRelaxationFraction = 0.40;
inline constexpr double minimumCriticalHillslopeGradient = 0.42;
inline constexpr double maximumCriticalHillslopeGradient = 1.65;
inline constexpr double maximumNonlinearSlopeRatioSquared = 0.88;
inline constexpr double minimumHillslopeDiffusivitySquareMetersPerYear = 0.002;
inline constexpr double maximumHillslopeDiffusivitySquareMetersPerYear = 0.045;
inline constexpr double maximumStableHillslopeDiffusionNumber = 0.16;
inline constexpr double talusGenerationCriticalSlopeRatio = 0.70;
inline constexpr std::uint32_t maximumHorizonCrossingsPerImplicitStep = 6U;

} // namespace derivean::engine::mesoscaleIncision
