#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "mantle-convection/schema/MantleConvectionConfiguration.hpp"

#include <cstdint>

namespace derivean::simulation::crustalTectonics {

struct CrustalTectonicsConfiguration {
    bool enableMantleConvection = true;
    bool enableCrustalDeformation = true;
    bool enableVolcanism = true;
    bool enablePetrologicReactions = true;
    bool enableCrustalSurface = true;
    bool enableHydrostaticEquilibrium = true;
    bool enableTidalPotential = true;
    mantleConvection::MantleConvectionConfiguration convectionConfiguration{};
    crustalSurface::CrustalSurfaceConfiguration crustalSurfaceConfiguration{};
    astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
    double minimumTectonicStrainRatePerSecond = defaultMinimumTectonicStrainRatePerSecond;
    double andersonDivergenceToShearRatio = defaultAndersonDivergenceToShearRatio;
    double flexuralSpreadingLubricationFactor = defaultFlexuralSpreadingLubricationFactor;
    double maximumCrustalCourantNumber = defaultMaximumCrustalCourantNumber;
    std::uint32_t maximumCrustalSubsteps = defaultMaximumCrustalSubsteps;
    double kozenyCarmanPermeabilityDenominator = defaultKozenyCarmanPermeabilityDenominator;
    double lithosphericDikeResistanceFactor = defaultLithosphericDikeResistanceFactor;
    double maximumVolcanicSurfaceExchangeFraction = defaultMaximumVolcanicSurfaceExchangeFraction;
    double maximumVolcanicSourceMeltExtractionFraction = defaultMaximumVolcanicSourceMeltExtractionFraction;
    double speciesMassConservationRelativeTolerance = defaultTectonicsSpeciesMassRelativeTolerance;
    double energyBalanceRelativeTolerance = defaultTectonicsEnergyBalanceRelativeTolerance;
};

} // namespace derivean::simulation::crustalTectonics
