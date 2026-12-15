#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "mantle-convection/schema/MantleConvectionConfiguration.hpp"

#include <cstdint>

namespace derivean::simulation::crustalTectonics {

struct CrustalTectonicsConfiguration {
    bool enableMantleConvection = true;
    bool enableCrustalDeformation = true;
    bool enableVolcanism = true;
    bool enableHydrostaticEquilibrium = true;
    bool enableTidalPotential = true;
    mantleConvection::MantleConvectionConfiguration convectionConfiguration{};
    astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
    double minimumTectonicStrainRatePerSecond = defaultMinimumTectonicStrainRatePerSecond;
    double andersonDivergenceToShearRatio = defaultAndersonDivergenceToShearRatio;
    double basalCrustalCouplingEfficiency = defaultBasalCrustalCouplingEfficiency;
    double flexuralSpreadingLubricationFactor = defaultFlexuralSpreadingLubricationFactor;
    double maximumCrustalCourantNumber = defaultMaximumCrustalCourantNumber;
    std::uint32_t maximumCrustalSubsteps = defaultMaximumCrustalSubsteps;
    double kozenyCarmanPermeabilityDenominator = defaultKozenyCarmanPermeabilityDenominator;
    double lithosphericDikeResistanceFactor = defaultLithosphericDikeResistanceFactor;
    double maximumVolcanicSurfaceExchangeFraction = defaultMaximumVolcanicSurfaceExchangeFraction;
    double maximumVolcanicSourceMeltExtractionFraction = defaultMaximumVolcanicSourceMeltExtractionFraction;
    double volcanicShieldRetentionFraction = defaultVolcanicShieldRetentionFraction;
    double speciesMassConservationRelativeTolerance = defaultTectonicsSpeciesMassRelativeTolerance;
    double energyBalanceRelativeTolerance = defaultTectonicsEnergyBalanceRelativeTolerance;
};

} // namespace derivean::simulation::crustalTectonics
