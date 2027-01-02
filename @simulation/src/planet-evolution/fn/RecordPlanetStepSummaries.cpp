#include "planet-evolution/fn/RecordPlanetStepSummaries.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>

namespace derivean::simulation::planetEvolution::detail {

void accumulateImpactSummary(columnImpacts::ColumnImpactStepSummary& destination,
                             const columnImpacts::ColumnImpactStepSummary& increment) noexcept {
    destination.incomingBolideCount += increment.incomingBolideCount;
    destination.airburstBolideCount += increment.airburstBolideCount;
    destination.solidCrustImpactCount += increment.solidCrustImpactCount;
    destination.moltenTargetImpactCount += increment.moltenTargetImpactCount;
    destination.resolvedBasinCount += increment.resolvedBasinCount;
    destination.subResolutionCraterCount += increment.subResolutionCraterCount;
    destination.plateCrackingImpactCount += increment.plateCrackingImpactCount;
    destination.newlyFracturedEdgeCount += increment.newlyFracturedEdgeCount;
    destination.incomingMassKilograms += increment.incomingMassKilograms;
    destination.accretedCoreMassKilograms += increment.accretedCoreMassKilograms;
    destination.accretedIronMassKilograms += increment.accretedIronMassKilograms;
    destination.accretedSilicateMassKilograms += increment.accretedSilicateMassKilograms;
    destination.accretedVolatileMassKilograms += increment.accretedVolatileMassKilograms;
    destination.escapedMassKilograms += increment.escapedMassKilograms;
    destination.atmosphericEscapeMassKilograms += increment.atmosphericEscapeMassKilograms;
    destination.deliveredKineticEnergyJoules += increment.deliveredKineticEnergyJoules;
    destination.incomingEnthalpyJoules += increment.incomingEnthalpyJoules;
    destination.atmosphericHeatingEnergyJoules += increment.atmosphericHeatingEnergyJoules;
    destination.shockThermalEnergyJoules += increment.shockThermalEnergyJoules;
    destination.impactMeltVolumeCubicMeters += increment.impactMeltVolumeCubicMeters;
    destination.seismicRadiatedEnergyJoules += increment.seismicRadiatedEnergyJoules;
    destination.ejectaAndExcavationEnergyJoules += increment.ejectaAndExcavationEnergyJoules;
    destination.escapedEjectaKineticEnergyJoules += increment.escapedEjectaKineticEnergyJoules;
    destination.atmosphericEscapeKineticEnergyJoules += increment.atmosphericEscapeKineticEnergyJoules;
    destination.excavatedCrustMassKilograms += increment.excavatedCrustMassKilograms;
    destination.maximumCraterDiameterMeters =
        std::max(destination.maximumCraterDiameterMeters, increment.maximumCraterDiameterMeters);
    destination.maximumCraterExcavationDepthMeters =
        std::max(destination.maximumCraterExcavationDepthMeters, increment.maximumCraterExcavationDepthMeters);
    destination.incomingLinearMomentumKilogramMetersPerSecond =
        core::addVectors(destination.incomingLinearMomentumKilogramMetersPerSecond,
                         increment.incomingLinearMomentumKilogramMetersPerSecond);
    destination.deliveredLinearMomentumKilogramMetersPerSecond =
        core::addVectors(destination.deliveredLinearMomentumKilogramMetersPerSecond,
                         increment.deliveredLinearMomentumKilogramMetersPerSecond);
    destination.escapedLinearMomentumKilogramMetersPerSecond =
        core::addVectors(destination.escapedLinearMomentumKilogramMetersPerSecond,
                         increment.escapedLinearMomentumKilogramMetersPerSecond);
    destination.escapedLinearMomentumBoundKilogramMetersPerSecond +=
        increment.escapedLinearMomentumBoundKilogramMetersPerSecond;
    destination.incomingAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(destination.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                         increment.incomingAngularMomentumKilogramMetersSquaredPerSecond);
    destination.deliveredAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(destination.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                         increment.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    destination.escapedAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(destination.escapedAngularMomentumKilogramMetersSquaredPerSecond,
                         increment.escapedAngularMomentumKilogramMetersSquaredPerSecond);
}

void accumulateAtmosphereSummary(columnAtmosphere::ColumnAtmosphereStepSummary& destination,
                                 const columnAtmosphere::ColumnAtmosphereStepSummary& increment) noexcept {
    destination.magmaOceanDegassedWaterMassKilograms += increment.magmaOceanDegassedWaterMassKilograms;
    destination.magmaOceanDegassedCarbonDioxideMassKilograms += increment.magmaOceanDegassedCarbonDioxideMassKilograms;
    destination.magmaOceanDegassedNitrogenMassKilograms += increment.magmaOceanDegassedNitrogenMassKilograms;
    destination.volcanicOutgassedWaterMassKilograms += increment.volcanicOutgassedWaterMassKilograms;
    destination.volcanicOutgassedCarbonDioxideMassKilograms += increment.volcanicOutgassedCarbonDioxideMassKilograms;
    destination.volcanicOutgassedNitrogenMassKilograms += increment.volcanicOutgassedNitrogenMassKilograms;
    destination.weatheredCarbonDioxideMassKilograms += increment.weatheredCarbonDioxideMassKilograms;
    destination.subductedCarbonateRecycledMassKilograms += increment.subductedCarbonateRecycledMassKilograms;
    destination.subductedWaterRegassedMassKilograms += increment.subductedWaterRegassedMassKilograms;
    destination.subductedNitrogenRegassedMassKilograms += increment.subductedNitrogenRegassedMassKilograms;
    destination.thermallyDecarbonatedMassKilograms += increment.thermallyDecarbonatedMassKilograms;
    destination.condensedWaterMassChangeKilograms += increment.condensedWaterMassChangeKilograms;
    destination.condensedSilicateRainMassKilograms += increment.condensedSilicateRainMassKilograms;
    destination.vaporizedSilicateMassKilograms += increment.vaporizedSilicateMassKilograms;
    destination.spaceEscapedMassKilograms += increment.spaceEscapedMassKilograms;
}

void accumulateBiosphereSummary(columnBiosphere::ColumnBiosphereStepSummary& destination,
                                const columnBiosphere::ColumnBiosphereStepSummary& increment) noexcept {
    destination.habitableSunlitOceanFraction = increment.habitableSunlitOceanFraction;
    destination.subaerialLandFraction = increment.subaerialLandFraction;
    destination.buriedOrganicCarbonMassKilograms += increment.buriedOrganicCarbonMassKilograms;
    destination.terrestrialBuriedOrganicCarbonMassKilograms += increment.terrestrialBuriedOrganicCarbonMassKilograms;
    destination.oxygenProducedMassKilograms += increment.oxygenProducedMassKilograms;
    destination.volcanicAndCrustalOxygenTitratedMassKilograms +=
        increment.volcanicAndCrustalOxygenTitratedMassKilograms;
    destination.oxidativeWeatheringCarbonMassKilograms += increment.oxidativeWeatheringCarbonMassKilograms;
    destination.subductedRedoxCarbonDioxideMassKilograms += increment.subductedRedoxCarbonDioxideMassKilograms;
    destination.meanLandSoilThicknessMeters = increment.meanLandSoilThicknessMeters;
    destination.meanLandBiomassCarbonDensityKilogramsPerSquareMeter =
        increment.meanLandBiomassCarbonDensityKilogramsPerSquareMeter;
    destination.vegetatedLandFraction = increment.vegetatedLandFraction;
}

void accumulateHydrosphereSummary(columnHydrosphere::ColumnHydrosphereStepSummary& destination,
                                  const columnHydrosphere::ColumnHydrosphereStepSummary& increment) noexcept {
    destination.activeWetBasinCount = increment.activeWetBasinCount;
    destination.wetColumnCount = increment.wetColumnCount;
    destination.drySubZeroColumnCount = increment.drySubZeroColumnCount;
    destination.iceCoveredColumnCount = increment.iceCoveredColumnCount;
    destination.wetSurfaceAreaFraction = increment.wetSurfaceAreaFraction;
    destination.seaIceAreaFraction = increment.seaIceAreaFraction;
    destination.totalSurfaceWaterMassKilograms = increment.totalSurfaceWaterMassKilograms;
    destination.totalSeaIceMassKilograms = increment.totalSeaIceMassKilograms;
    destination.evaporatedWaterMassKilograms += increment.evaporatedWaterMassKilograms;
    destination.precipitatedWaterMassKilograms += increment.precipitatedWaterMassKilograms;
    destination.boiledWaterMassKilograms += increment.boiledWaterMassKilograms;
    destination.maximumWaterDepthMeters = increment.maximumWaterDepthMeters;
    destination.maximumSeaIceThicknessMeters = increment.maximumSeaIceThicknessMeters;
    destination.minimumBasinSurfaceElevationMeters = increment.minimumBasinSurfaceElevationMeters;
    destination.maximumBasinSurfaceElevationMeters = increment.maximumBasinSurfaceElevationMeters;
}

void accumulateErosionSummary(columnErosion::ColumnErosionStepSummary& destination,
                              const columnErosion::ColumnErosionStepSummary& increment) noexcept {
    destination.fluvialTransportedCrustMassKilograms += increment.fluvialTransportedCrustMassKilograms;
    destination.glacialTransportedCrustMassKilograms += increment.glacialTransportedCrustMassKilograms;
    destination.coastalTransportedCrustMassKilograms += increment.coastalTransportedCrustMassKilograms;
    destination.transportedCrustMassKilograms += increment.transportedCrustMassKilograms;
    destination.maximumFluvialIncisionDepthMeters =
        std::max(destination.maximumFluvialIncisionDepthMeters, increment.maximumFluvialIncisionDepthMeters);
    destination.maximumGlacialOverdeepeningMeters =
        std::max(destination.maximumGlacialOverdeepeningMeters, increment.maximumGlacialOverdeepeningMeters);
    destination.maximumCoastalRetreatMeters =
        std::max(destination.maximumCoastalRetreatMeters, increment.maximumCoastalRetreatMeters);
    destination.activeFluvialColumnCount =
        std::max(destination.activeFluvialColumnCount, increment.activeFluvialColumnCount);
    destination.activeGlacialColumnCount =
        std::max(destination.activeGlacialColumnCount, increment.activeGlacialColumnCount);
    destination.activeCoastalEdgeCount = std::max(destination.activeCoastalEdgeCount, increment.activeCoastalEdgeCount);
}

void accumulateAeolianSummary(columnAeolian::ColumnAeolianStepSummary& destination,
                              const columnAeolian::ColumnAeolianStepSummary& increment) noexcept {
    destination.surfaceAirDensityKilogramsPerCubicMeter = increment.surfaceAirDensityKilogramsPerCubicMeter;
    destination.optimalGrainDiameterMeters = increment.optimalGrainDiameterMeters;
    destination.saltationThresholdFrictionVelocityMetersPerSecond =
        increment.saltationThresholdFrictionVelocityMetersPerSecond;
    destination.characteristicWindFrictionVelocityMetersPerSecond =
        increment.characteristicWindFrictionVelocityMetersPerSecond;
    destination.saltationMassFluxKilogramsPerMeterSecond = increment.saltationMassFluxKilogramsPerMeterSecond;
    destination.macroTopographicDiffusivitySquareMetersPerSecond =
        increment.macroTopographicDiffusivitySquareMetersPerSecond;
    destination.craterAbrasionDiffusivitySquareMetersPerSecond =
        increment.craterAbrasionDiffusivitySquareMetersPerSecond;
    destination.transportedCrustMassKilograms += increment.transportedCrustMassKilograms;
    destination.transportSubsteps += increment.transportSubsteps;
}

void accumulateMantleSummary(columnMantle::ColumnMantleStepSummary& destination,
                             const columnMantle::ColumnMantleStepSummary& increment) noexcept {
    destination.helmholtzIterations += increment.helmholtzIterations;
    destination.advectionSubsteps += increment.advectionSubsteps;
    destination.maximumMantleVelocityMetersPerSecond =
        std::max(destination.maximumMantleVelocityMetersPerSecond, increment.maximumMantleVelocityMetersPerSecond);
    destination.maximumBasalTractionPascals =
        std::max(destination.maximumBasalTractionPascals, increment.maximumBasalTractionPascals);
}

void accumulateTectonicsAndFractureSummary(columnTectonics::ColumnTectonicsStepSummary& tectonicsDestination,
                                           columnFracture::ColumnFractureStepSummary& fractureDestination,
                                           const columnTectonics::ColumnTectonicsStepSummary& increment,
                                           std::uint32_t substepImpactFracturedEdges) noexcept {
    tectonicsDestination.velocitySolverIterations += increment.velocitySolverIterations;
    tectonicsDestination.picardIterations += increment.picardIterations;
    tectonicsDestination.velocitySolveCount += increment.velocitySolveCount;
    tectonicsDestination.advectionSubsteps += increment.advectionSubsteps;
    tectonicsDestination.maximumPlateSpeedMetersPerSecond =
        std::max(tectonicsDestination.maximumPlateSpeedMetersPerSecond, increment.maximumPlateSpeedMetersPerSecond);
    tectonicsDestination.maximumSlabPullLoadKilogramsPerSquareMeter =
        std::max(tectonicsDestination.maximumSlabPullLoadKilogramsPerSquareMeter,
                 increment.maximumSlabPullLoadKilogramsPerSquareMeter);
    tectonicsDestination.ridgeBasaltEmplacedKilograms += increment.ridgeBasaltEmplacedKilograms;
    tectonicsDestination.decompressionMeltEmplacedKilograms += increment.decompressionMeltEmplacedKilograms;
    tectonicsDestination.subductedBasaltRecycledKilograms += increment.subductedBasaltRecycledKilograms;
    tectonicsDestination.locallyRecycledCarbonateCarbonDioxideKilograms +=
        increment.locallyRecycledCarbonateCarbonDioxideKilograms;
    tectonicsDestination.locallyRecycledPoreFluidMassKilograms += increment.locallyRecycledPoreFluidMassKilograms;
    tectonicsDestination.arcFelsicProducedKilograms += increment.arcFelsicProducedKilograms;
    tectonicsDestination.archeanTtgFelsicProducedKilograms += increment.archeanTtgFelsicProducedKilograms;
    tectonicsDestination.segregatedCoreIronMassKilograms += increment.segregatedCoreIronMassKilograms;
    tectonicsDestination.newlyFracturedEdgeCount += increment.newlyFracturedEdgeCount;
    tectonicsDestination.activeDamagedEdgeCount = increment.activeDamagedEdgeCount;
    tectonicsDestination.maximumTectonicStressPascals =
        std::max(tectonicsDestination.maximumTectonicStressPascals, increment.maximumTectonicStressPascals);
    tectonicsDestination.maximumTensileStressPascals =
        std::max(tectonicsDestination.maximumTensileStressPascals, increment.maximumTensileStressPascals);
    tectonicsDestination.maximumEdgeDamage =
        std::max(tectonicsDestination.maximumEdgeDamage, increment.maximumEdgeDamage);
    tectonicsDestination.maximumStrainRatePerSecond =
        std::max(tectonicsDestination.maximumStrainRatePerSecond, increment.maximumStrainRatePerSecond);

    fractureDestination.newlyFracturedEdgeCount += increment.newlyFracturedEdgeCount + substepImpactFracturedEdges;
    fractureDestination.activeDamagedEdgeCount = increment.activeDamagedEdgeCount;
    fractureDestination.maximumTensileStressPascals =
        std::max(fractureDestination.maximumTensileStressPascals, increment.maximumTensileStressPascals);
    fractureDestination.maximumEdgeDamage =
        std::max(fractureDestination.maximumEdgeDamage, increment.maximumEdgeDamage);
    fractureDestination.maximumStrainRatePerSecond =
        std::max(fractureDestination.maximumStrainRatePerSecond, increment.maximumStrainRatePerSecond);
}

void accumulateFlexureSummary(columnFlexure::ColumnFlexureStepSummary& destination,
                              const columnFlexure::ColumnFlexureStepSummary& increment) noexcept {
    destination.solverIterations += increment.solverIterations;
    destination.solverRelativeResidual = increment.solverRelativeResidual;
    destination.maximumEffectiveElasticThicknessMeters =
        std::max(destination.maximumEffectiveElasticThicknessMeters, increment.maximumEffectiveElasticThicknessMeters);
    destination.minimumFlexuralDeflectionMeters = increment.minimumFlexuralDeflectionMeters;
    destination.maximumFlexuralDeflectionMeters = increment.maximumFlexuralDeflectionMeters;
}

} // namespace derivean::simulation::planetEvolution::detail
