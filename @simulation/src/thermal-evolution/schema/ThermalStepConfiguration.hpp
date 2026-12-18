#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "thermal-evolution/constant/ThermalEvolutionConstants.hpp"

#include <cstdint>

namespace derivean::simulation::thermalEvolution {

struct ThermalStepConfiguration {
    astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
    double spaceTemperatureKelvin = cosmicMicrowaveBackgroundTemperatureKelvin;
    double maximumRelativeTemperatureChangePerSubstep = defaultMaximumRelativeTemperatureChangePerSubstep;
    std::uint32_t maximumAdaptiveSubsteps = defaultMaximumAdaptiveSubsteps;
    double newtonRelativeTolerance = defaultNewtonRelativeTolerance;
    std::uint32_t maximumNewtonIterations = defaultMaximumNewtonIterations;
    double conjugateGradientRelativeTolerance = defaultConjugateGradientRelativeTolerance;
    std::uint32_t maximumConjugateGradientIterations = defaultMaximumConjugateGradientIterations;
    double energyBalanceRelativeTolerance = defaultEnergyBalanceRelativeTolerance;
    double moltenConvectiveSkinMeters = defaultMoltenConvectiveSkinMeters;
    bool enableSolarInsolation = true;
    bool enableSurfaceRadiation = true;
    bool enableSurfaceConductiveLid = true;
    bool enableRadiogenicHeating = true;
    bool enableTidalHeating = true;
    bool enableThermalConduction = true;
    bool enableMagmaOceanConvectiveTransport = true;
};

} // namespace derivean::simulation::thermalEvolution
