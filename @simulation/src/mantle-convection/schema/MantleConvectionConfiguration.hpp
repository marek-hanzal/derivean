#pragma once

#include "mantle-convection/constant/MantleConvectionConstants.hpp"

#include <cstdint>

namespace derivean::simulation::mantleConvection {

struct MantleConvectionConfiguration {
    bool enableViscousDissipationHeating = true;
    bool enableChemicalStratificationBarrier = true;
    bool enableHorizontalViscousShearCoupling = true;
    double stokesDragCoefficient = defaultStokesConvectionDragCoefficient;
    double convectiveLengthFraction = defaultConvectiveLengthFraction;
    double viscousShearCouplingLengthFraction = defaultViscousShearCouplingLengthFraction;
    double viscousShearFilterRelativeTolerance = defaultViscousShearFilterRelativeTolerance;
    std::uint32_t maximumViscousShearFilterIterations = defaultMaximumViscousShearFilterIterations;
    double minimumCreepingViscosityPascalSeconds = defaultMinimumCreepingViscosityPascalSeconds;
    double maximumCreepingViscosityPascalSeconds = defaultMaximumCreepingViscosityPascalSeconds;
    double chemicalStratificationReferenceContrastKelvin = defaultChemicalStratificationReferenceContrastKelvin;
    double criticalChemicalBuoyancyRatio = defaultCriticalChemicalBuoyancyRatio;
    double targetAdvectionCourantNumber = defaultTargetAdvectionCourantNumber;
    double maximumAdvectionCourantNumber = defaultMaximumAdvectionCourantNumber;
    std::uint32_t maximumAdvectionSubsteps = defaultMaximumAdvectionSubsteps;
    double pressureGaugeRegularization = defaultPressureGaugeRegularization;
    double pressureRelativeTolerance = defaultPressureRelativeTolerance;
    std::uint32_t maximumPressureSolverIterations = defaultMaximumPressureSolverIterations;
    double speciesMassConservationRelativeTolerance = defaultConvectionSpeciesMassRelativeTolerance;
    double energyBalanceRelativeTolerance = defaultConvectionEnergyBalanceRelativeTolerance;
};

} // namespace derivean::simulation::mantleConvection
