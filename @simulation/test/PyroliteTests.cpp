#include "SimulationTestSupport.hpp"
#include "interior/fn/MantleThermodynamics.hpp"
#include "magma/fn/LocalSilicate.hpp"
#include "magma/fn/SilicateDensity.hpp"
#include "pyrolite/fn/LiquidState.hpp"

#include <cmath>

namespace derivean::simulation::test {
namespace {

void checkLiquidPotential(int& failures, double pressure, double temperature) {
    const auto density = pyrolite::meltDensityKilogramsPerCubicMeter(pressure, temperature);
    requireSimulationCondition(failures, density.has_value(), "Compressed liquid root converged");
    if (!density) {
        return;
    }
    const auto properties = interior::evaluateMelt(*density, temperature);
    requireSimulationNear(failures, "Liquid pressure", properties.pressurePascals, pressure, .005, "Pa");
    requireSimulationCondition(
        failures, properties.isothermalBulkModulusPascals > 0. && properties.thermalExpansionPerKelvin > 0.,
        "Stable branch");
    constexpr double step = .1;
    const auto warmer = pyrolite::meltDensityKilogramsPerCubicMeter(pressure, temperature + step).value();
    const auto cooler = pyrolite::meltDensityKilogramsPerCubicMeter(pressure, temperature - step).value();
    requireSimulationNear(failures, "Dilatation", (cooler - warmer) / (2. * step * *density),
                          properties.thermalExpansionPerKelvin, 1.e-11, "1/K");
}

} // namespace

int runPyroliteTests() {
    int failures = 0;
    using pyrolite::solidDensityKilogramsPerCubicMeter;
    // gdrift SLB_21_pyroliteCFMAS node and arithmetic mean of four adjacent nodes.
    requireSimulationNear(failures, "Mineral table", solidDensityKilogramsPerCubicMeter(120.e9, 4500.).value(), 5266.31,
                          1.e-8, "kg/m³");
    requireSimulationNear(failures, "Mineral interpolation",
                          solidDensityKilogramsPerCubicMeter(100.05e9, 4475.).value(), 5072.615654761905, 1.e-8,
                          "kg/m³");
    // Unanchored BurnMan volumes and masses at fixed 4500 K proportions. The
    // table anchor differs by 0.49 kg/m³ at this pressure.
    requireSimulationNear(failures, "Hot crystals", solidDensityKilogramsPerCubicMeter(120.e9, 5000.).value(), 5229.51,
                          1., "kg/m³");
    requireSimulationCondition(
        failures,
        solidDensityKilogramsPerCubicMeter(70.e9, 4501.) && solidDensityKilogramsPerCubicMeter(140.e9, 5500.) &&
            !solidDensityKilogramsPerCubicMeter(70.e9 - 1., 4501.) &&
            !solidDensityKilogramsPerCubicMeter(140.e9 + 1., 4500.) &&
            !solidDensityKilogramsPerCubicMeter(120.e9, 5501.) && !solidDensityKilogramsPerCubicMeter(0., 299.),
        "Reject unsupported crystal states");
    // The hot-crystal extension starts deeper than all of these knots.
    for (double pressure : {0., 22.5e9, 36.e9, 61.e9, 70.e9}) {
        requireSimulationCondition(failures,
                                   magma::meltingInterval(pressure).value().liquidusKelvin <
                                       pyrolite::maximumSolidTableTemperatureKelvin,
                                   "Crystals below 70 GPa stay within the original solid table");
    }
    // A previous mixture density is a numerical hint. At 2,000 K and
    // 1,550 kg/m³ the trial has negative bulk modulus, but the root is stable.
    for (double temperature : {2000., 3000., 5500.}) {
        for (double pressure : {0., 140.e9}) {
            const double expected = pyrolite::meltDensityKilogramsPerCubicMeter(pressure, temperature).value();
            for (double initial : {1550., 6000.}) {
                const auto actual = pyrolite::meltDensityKilogramsPerCubicMeter(pressure, temperature, initial);
                requireSimulationNear(failures, "Liquid density independent of starting estimate", actual.value_or(-1.),
                                      expected, 1.e-9, "kg/m³");
            }
        }
    }
    const double liquidDensity = pyrolite::meltDensityKilogramsPerCubicMeter(120.e9, 4500.).value();
    for (double fraction : {0., .25, 1.}) {
        const auto mixture = magma::silicateVolume(120.e9, {0., 4500., fraction}).value();
        const double meltVolume = 4. * fraction / liquidDensity;
        const double volume = (4. - 4. * fraction) / 5266.31 + meltVolume;
        requireSimulationNear(failures, "Volume of four kilograms", 4. / mixture.densityKilogramsPerCubicMeter, volume,
                              1.e-14, "m³");
        requireSimulationNear(failures, "Liquid volume fraction", mixture.meltVolumeFraction, meltVolume / volume,
                              1.e-14, "1");
    }
    requireSimulationCondition(failures,
                               magma::silicateVolume(0., {0., 1000., 0.}) &&
                                   !magma::silicateVolume(0., {0., 1700., .5}) &&
                                   !magma::silicateVolume(0., {0., 2500., 1.1}),
                               "A missing phase needs no density, an unsupported mixture remains unavailable");
    using pyrolite::meltDensityKilogramsPerCubicMeter;
    for (double pressure : {1.e5, 47.e9, 135.e9}) {
        for (double temperature : {2100., 3500., 4000., 5000., 5400.}) {
            checkLiquidPotential(failures, pressure, temperature);
        }
    }
    // Caracas Table 2, unused intermediate isotherm. Check against its fitted uncertainty.
    requireSimulationNear(failures, "Pyrolite at 4000 K", meltDensityKilogramsPerCubicMeter(0., 4000.).value(), 2030.,
                          70., "kg/m³");
    requireSimulationCondition(failures,
                               !meltDensityKilogramsPerCubicMeter(-1., 4000.) &&
                                   !meltDensityKilogramsPerCubicMeter(140.e9 + 1., 4000.) &&
                                   !meltDensityKilogramsPerCubicMeter(1.e5, 6000.),
                               "Reject unsupported states without clamping");
    return failures;
}

} // namespace derivean::simulation::test
