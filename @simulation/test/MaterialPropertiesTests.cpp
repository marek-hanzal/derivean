#include "SimulationTestSupport.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"

#include <cmath>

namespace derivean::simulation::test {

int runMaterialPropertiesTests() {
    int failureCount = 0;

    const material::LinearRgbColor colorCold = material::computeBlackbodyLinearRgb(300.0);
    const material::LinearRgbColor colorCool = material::computeBlackbodyLinearRgb(1600.0);
    const material::LinearRgbColor colorHot = material::computeBlackbodyLinearRgb(2500.0);
    requireSimulationCondition(failureCount,
                               colorCold.redChannel == 0.0 && colorCold.greenChannel == 0.0 &&
                                   colorCold.blueChannel == 0.0 && colorHot.redChannel > colorCool.redChannel &&
                                   colorHot.greenChannel > colorCool.greenChannel,
                               "Planck blackbody emission vanishes below 500 K and increases monotonically with T");

    const double flux2250 = material::computeRadiativeHeatFluxWattsPerSquareMeter(
        0.96, 2250.0, material::cosmicMicrowaveBackgroundTemperatureKelvin);
    const double expectedFlux2250 =
        0.96 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        (std::pow(2250.0, 4.0) - std::pow(material::cosmicMicrowaveBackgroundTemperatureKelvin, 4.0));
    const double equilibriumFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(0.96, 300.0, 300.0);
    const double zeroEmissivityFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(0.0, 2250.0, 2.7255);
    const double warmingFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(0.96, 200.0, 300.0);
    requireSimulationCondition(failureCount,
                               std::abs(flux2250 - expectedFlux2250) / expectedFlux2250 < 1.0e-14 &&
                                   equilibriumFlux == 0.0 && zeroEmissivityFlux == 0.0 && warmingFlux < 0.0,
                               "Stefan-Boltzmann radiative flux matches sigma * epsilon * (T^4 - T_space^4) to 1e-14");
    return failureCount;
}

} // namespace derivean::simulation::test
