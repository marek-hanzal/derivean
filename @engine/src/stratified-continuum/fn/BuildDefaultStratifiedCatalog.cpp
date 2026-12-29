#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"

namespace derivean::engine::stratifiedContinuum {

namespace detail {
void populateDefaultCarrierFluidAndReactiveSpeciesRows(StratifiedContinuumMaterialCatalog& catalog) noexcept;
} // namespace detail

StratifiedContinuumMaterialCatalog buildDefaultStratifiedContinuumCatalog() noexcept {
    StratifiedContinuumMaterialCatalog catalog{};

    // Solid end-member 0: Crystalline mafic silicate matrix (Carmichael 1989; Snow 1969 fracture flow).
    catalog.solidMaterialRows[maficSilicateEndMemberSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'950.0,
        .characteristicGrainDiameterMeters = 2.0e-5,
        .minimumPorosityFraction = 0.01,
        .maximumPorosityFraction = 0.45,
        .percolationCollapsePorosityThreshold = 0.72,
        .residualSaturationFraction = 0.03,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 0.9,
        .vanGenuchtenPoreSizeExponent = 2.0,
        .uncementedTensileStrengthMegapascals = 0.50,
        .cementedTensileStrengthMegapascals = 11.0,
        .shearToTensileStrengthRatio = 2.5,
        .stressLockingScaleMegapascals = 0.30,
        .baselineRecessionRateMetersPerSecond = 2.0e-8,
        .cementationRecessionSuppressionFraction = 0.95,
        .poreSaturationRecessionAmplification = 1.0,
        .brittleDamageRecessionAmplification = 2.5,
        .reactiveSpecificSurfaceAreaPerMeter = 60.0,
        .primaryReactiveSpeciesRowIndex = progradeSilicaSpeciesRowIndex,
        .solubleSolidMassFraction = 0.05,
        .dryDiffuseReflectance = 0.20,
        .dryDiffuseAlbedoRedGreenBlue = {0.21, 0.20, 0.19},
        .drySurfaceRoughness = 0.84,
        .volumetricMatterClassTag = 0U,
        .fractureApertureAtUnitDamageMeters = 4.0e-3,
        .fractureSpacingMeters = 0.8,
    };

    // Solid end-member 1: Crystalline felsic silicate matrix (Carmichael 1989; Snow 1969 fracture flow).
    catalog.solidMaterialRows[felsicSilicateEndMemberSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'680.0,
        .characteristicGrainDiameterMeters = 2.5e-5,
        .minimumPorosityFraction = 0.01,
        .maximumPorosityFraction = 0.45,
        .percolationCollapsePorosityThreshold = 0.72,
        .residualSaturationFraction = 0.03,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 0.95,
        .vanGenuchtenPoreSizeExponent = 2.05,
        .uncementedTensileStrengthMegapascals = 0.55,
        .cementedTensileStrengthMegapascals = 12.0,
        .shearToTensileStrengthRatio = 2.5,
        .stressLockingScaleMegapascals = 0.32,
        .baselineRecessionRateMetersPerSecond = 1.6e-8,
        .cementationRecessionSuppressionFraction = 0.96,
        .poreSaturationRecessionAmplification = 1.0,
        .brittleDamageRecessionAmplification = 2.4,
        .reactiveSpecificSurfaceAreaPerMeter = 55.0,
        .primaryReactiveSpeciesRowIndex = progradeSilicaSpeciesRowIndex,
        .solubleSolidMassFraction = 0.04,
        .dryDiffuseReflectance = 0.36,
        .dryDiffuseAlbedoRedGreenBlue = {0.38, 0.35, 0.33},
        .drySurfaceRoughness = 0.82,
        .volumetricMatterClassTag = 0U,
        .fractureApertureAtUnitDamageMeters = 3.5e-3,
        .fractureSpacingMeters = 0.9,
    };

    // Solid end-member 2: Coarse granular siliciclastic matrix (Sclater & Christie 1980; Bruthans et al. 2014).
    catalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'650.0,
        .characteristicGrainDiameterMeters = 3.0e-4,
        .minimumPorosityFraction = 0.04,
        .maximumPorosityFraction = 0.65,
        .percolationCollapsePorosityThreshold = 0.72,
        .residualSaturationFraction = 0.05,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 1.6,
        .vanGenuchtenPoreSizeExponent = 2.4,
        .uncementedTensileStrengthMegapascals = 0.02,
        .cementedTensileStrengthMegapascals = 3.8,
        .shearToTensileStrengthRatio = 2.0,
        .stressLockingScaleMegapascals = 0.25,
        .baselineRecessionRateMetersPerSecond = 2.5e-7,
        .cementationRecessionSuppressionFraction = 0.90,
        .poreSaturationRecessionAmplification = 3.0,
        .brittleDamageRecessionAmplification = 3.5,
        .reactiveSpecificSurfaceAreaPerMeter = 180.0,
        .primaryReactiveSpeciesRowIndex = progradeSilicaSpeciesRowIndex,
        .solubleSolidMassFraction = 0.25,
        .dryDiffuseReflectance = 0.44,
        .dryDiffuseAlbedoRedGreenBlue = {0.475, 0.414, 0.326},
        .drySurfaceRoughness = 0.87,
        .volumetricMatterClassTag = 1U,
        .fractureApertureAtUnitDamageMeters = 2.0e-3,
        .fractureSpacingMeters = 1.0,
    };

    // Solid end-member 3: Fine laminar argillaceous matrix (Sclater & Christie 1980; Kozeny-Carman low permeability).
    catalog.solidMaterialRows[fineArgillaceousEndMemberSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'600.0,
        .characteristicGrainDiameterMeters = 3.0e-6,
        .minimumPorosityFraction = 0.02,
        .maximumPorosityFraction = 0.55,
        .percolationCollapsePorosityThreshold = 0.70,
        .residualSaturationFraction = 0.12,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 0.35,
        .vanGenuchtenPoreSizeExponent = 1.45,
        .uncementedTensileStrengthMegapascals = 0.04,
        .cementedTensileStrengthMegapascals = 1.6,
        .shearToTensileStrengthRatio = 1.8,
        .stressLockingScaleMegapascals = 0.45,
        .baselineRecessionRateMetersPerSecond = 5.0e-7,
        .cementationRecessionSuppressionFraction = 0.75,
        .poreSaturationRecessionAmplification = 3.5,
        .brittleDamageRecessionAmplification = 3.0,
        .reactiveSpecificSurfaceAreaPerMeter = 400.0,
        .primaryReactiveSpeciesRowIndex = progradeSilicaSpeciesRowIndex,
        .solubleSolidMassFraction = 0.15,
        .dryDiffuseReflectance = 0.28,
        .dryDiffuseAlbedoRedGreenBlue = {0.20, 0.19, 0.18},
        .drySurfaceRoughness = 0.90,
        .volumetricMatterClassTag = 4U,
        .fractureApertureAtUnitDamageMeters = 6.0e-4,
        .fractureSpacingMeters = 1.5,
    };

    // Solid end-member 4: Soluble crystalline carbonate matrix (Morse & Mackenzie 1990; Steefel & Lasaga 1994).
    catalog.solidMaterialRows[carbonateCrystallineEndMemberSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'710.0,
        .characteristicGrainDiameterMeters = 8.0e-5,
        .minimumPorosityFraction = 0.02,
        .maximumPorosityFraction = 0.85,
        .percolationCollapsePorosityThreshold = 0.78,
        .residualSaturationFraction = 0.04,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 1.2,
        .vanGenuchtenPoreSizeExponent = 2.0,
        .uncementedTensileStrengthMegapascals = 0.08,
        .cementedTensileStrengthMegapascals = 5.5,
        .shearToTensileStrengthRatio = 2.2,
        .stressLockingScaleMegapascals = 0.40,
        .baselineRecessionRateMetersPerSecond = 1.2e-7,
        .cementationRecessionSuppressionFraction = 0.88,
        .poreSaturationRecessionAmplification = 2.0,
        .brittleDamageRecessionAmplification = 3.0,
        .reactiveSpecificSurfaceAreaPerMeter = 260.0,
        .primaryReactiveSpeciesRowIndex = retrogradeSolubleSpeciesRowIndex,
        .solubleSolidMassFraction = 1.0,
        .dryDiffuseReflectance = 0.56,
        .dryDiffuseAlbedoRedGreenBlue = {0.56, 0.54, 0.49},
        .drySurfaceRoughness = 0.84,
        .volumetricMatterClassTag = 3U,
        .fractureApertureAtUnitDamageMeters = 3.0e-3,
        .fractureSpacingMeters = 1.0,
    };

    // Solid end-member 5: Highly soluble crystalline evaporite matrix (Warren 2010; Carmichael 1989).
    catalog.solidMaterialRows[evaporiteCrystallineEndMemberSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'160.0,
        .characteristicGrainDiameterMeters = 1.5e-5,
        .minimumPorosityFraction = 0.02,
        .maximumPorosityFraction = 0.85,
        .percolationCollapsePorosityThreshold = 0.78,
        .residualSaturationFraction = 0.06,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 0.85,
        .vanGenuchtenPoreSizeExponent = 1.85,
        .uncementedTensileStrengthMegapascals = 0.03,
        .cementedTensileStrengthMegapascals = 2.2,
        .shearToTensileStrengthRatio = 1.9,
        .stressLockingScaleMegapascals = 0.45,
        .baselineRecessionRateMetersPerSecond = 6.5e-7,
        .cementationRecessionSuppressionFraction = 0.68,
        .poreSaturationRecessionAmplification = 4.0,
        .brittleDamageRecessionAmplification = 2.8,
        .reactiveSpecificSurfaceAreaPerMeter = 340.0,
        .primaryReactiveSpeciesRowIndex = evaporiteSaltSpeciesRowIndex,
        .solubleSolidMassFraction = 1.0,
        .dryDiffuseReflectance = 0.68,
        .dryDiffuseAlbedoRedGreenBlue = {0.72, 0.70, 0.66},
        .drySurfaceRoughness = 0.76,
        .volumetricMatterClassTag = 3U,
        .fractureApertureAtUnitDamageMeters = 2.2e-3,
        .fractureSpacingMeters = 1.1,
    };

    // Solid end-member 6: Dense iron-oxide mineral matrix (hematite/goethite; Carmichael 1989).
    catalog.solidMaterialRows[ironOxideEndMemberSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 5'240.0,
        .characteristicGrainDiameterMeters = 1.5e-4,
        .minimumPorosityFraction = 0.02,
        .maximumPorosityFraction = 0.50,
        .percolationCollapsePorosityThreshold = 0.72,
        .residualSaturationFraction = 0.06,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 1.1,
        .vanGenuchtenPoreSizeExponent = 2.1,
        .uncementedTensileStrengthMegapascals = 0.30,
        .cementedTensileStrengthMegapascals = 8.5,
        .shearToTensileStrengthRatio = 2.4,
        .stressLockingScaleMegapascals = 0.22,
        .baselineRecessionRateMetersPerSecond = 4.0e-8,
        .cementationRecessionSuppressionFraction = 0.96,
        .poreSaturationRecessionAmplification = 1.2,
        .brittleDamageRecessionAmplification = 2.0,
        .reactiveSpecificSurfaceAreaPerMeter = 120.0,
        .primaryReactiveSpeciesRowIndex = ferricOxideSpeciesRowIndex,
        .solubleSolidMassFraction = 0.10,
        .dryDiffuseReflectance = 0.24,
        .dryDiffuseAlbedoRedGreenBlue = {0.36, 0.17, 0.11},
        .drySurfaceRoughness = 0.78,
        .volumetricMatterClassTag = 1U,
        .fractureApertureAtUnitDamageMeters = 1.2e-3,
        .fractureSpacingMeters = 1.5,
    };
    catalog.activeSolidMaterialRowCount = static_cast<std::uint32_t>(solidConstituentEndMemberCount);

    detail::populateDefaultCarrierFluidAndReactiveSpeciesRows(catalog);
    return catalog;
}

} // namespace derivean::engine::stratifiedContinuum
