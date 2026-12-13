#include "SimulationTestSupport.hpp"
#include "interior/fn/MantleThermodynamics.hpp"
#include "magma/fn/LocalSilicate.hpp"
#include "silicate-energy/fn/SilicateEnergy.hpp"

#include <cmath>
#include <limits>

namespace derivean::simulation::test {
namespace {

using magma::silicateAtEnergy;
using magma::silicateAtPressure;

// Integrate the measured isotherms numerically in density, independently
// of the strain primitive. Zero is the algebraic pressure intercept.
double compressionWork(double lower, double upper, unsigned intervals) {
    const double spacing = (upper - lower) / intervals;
    double sum = 0.;
    for (unsigned index = 0; index <= intervals; ++index) {
        const double density = lower + index * spacing;
        const double intercept = interior::evaluateMelt(density, 0.).pressurePascals;
        const double weight = index == 0 || index == intervals ? 1. : index % 2 == 0 ? 2. : 4.;
        sum += weight * intercept / (density * density);
    }
    return spacing * sum / 3.;
}

void checkReference(int& failures) {
    const auto solid = silicateAtPressure(0., 1393.811);
    const auto liquid = silicateAtPressure(0., 2014.497);
    const auto compressed = silicateAtPressure(55.e9, 4400.);
    requireSimulationCondition(failures, solid && liquid && compressed, "Dry solidus, liquidus and compressed melt");
    if (!solid || !liquid || !compressed) {
        return;
    }
    // Lebrun sensible + latent term exactly once. Allow double rounding.
    constexpr double liquidusEnergy = 1000. * (2014.497 - 1393.811) + 400000.;
    requireSimulationNear(failures, "0 Pa, 1393.811 K", solid->internalEnergyJoulesPerKilogram, 0., 1.e-8, "J/kg");
    requireSimulationNear(failures, "0 Pa, 2014.497 K", liquid->internalEnergyJoulesPerKilogram, liquidusEnergy, 1.e-8,
                          "J/kg");
    const double coarse =
        compressionWork(liquid->densityKilogramsPerCubicMeter, compressed->densityKilogramsPerCubicMeter, 128);
    const double fine =
        compressionWork(liquid->densityKilogramsPerCubicMeter, compressed->densityKilogramsPerCubicMeter, 256);
    requireSimulationNear(failures, "Simpson quadrature refinement at 55 GPa", coarse, fine, .001, "J/kg");
    const double expected = liquidusEnergy + 1700. * (4400. - 2014.497) + fine;
    requireSimulationNear(failures, "Thermal and compressive energy, 55 GPa, 4400 K",
                          compressed->internalEnergyJoulesPerKilogram, expected, .001, "J/kg");
}

void checkTransport(int& failures, const char* description, double pressure, double temperature, double density,
                    double ambientPressure, double ambientTemperature) {
    const auto origin = silicateAtPressure(pressure, temperature);
    requireSimulationCondition(failures, origin.has_value(), description);
    if (!origin) {
        return;
    }
    // Same mass and occupied volume at the destination. The exact solution
    // is the initial state, irrespective of the ambient pressure estimate.
    const auto transported =
        silicateAtEnergy(density, origin->internalEnergyJoulesPerKilogram, ambientPressure, ambientTemperature);
    requireSimulationCondition(failures, transported.has_value(), description);
    if (!transported) {
        return;
    }
    // The specific-volume solve and forward pressure solve have different
    // convergence variables. Allow 10⁻¹² of the full pressure and temperature ranges.
    requireSimulationNear(failures, description, transported->pressurePascals, pressure, .14, "Pa");
    requireSimulationNear(failures, description, transported->temperatureKelvin, temperature, 5.5e-9, "K");
    requireSimulationNear(failures, description, transported->meltFraction, origin->meltFraction, 1.e-11, "1");
}

void checkAcoustics(int& failures, const char* description, double pressure, double temperature) {
    const auto origin = silicateAtPressure(pressure, temperature);
    requireSimulationCondition(failures, origin.has_value(), description);
    if (!origin) {
        return;
    }
    const double density = origin->densityKilogramsPerCubicMeter;
    const auto displaced = [&](double change) {
        const double work = pressure * (1. / density - 1. / (density + change));
        return silicateAtEnergy(density + change, origin->internalEnergyJoulesPerKilogram + work, pressure,
                                temperature);
    };
    // Small adiabatic compression and expansion, away from phase and
    // table knots. A 10⁻⁶ density perturbation stays in the same interval.
    const double increment = 1.e-6 * density;
    const auto compressed = displaced(increment);
    const auto expanded = displaced(-increment);
    requireSimulationCondition(failures, compressed && expanded, description);
    if (!compressed || !expanded) {
        return;
    }
    const double slope = (compressed->pressurePascals - expanded->pressurePascals) / (2. * increment);
    // Allow ~1 part per million for pressure subtraction and the inverse tolerances.
    requireSimulationNear(failures, description, origin->soundSpeedMetersPerSecond, std::sqrt(slope), .01, "m/s");
    checkTransport(failures, description, pressure, temperature, density, 0., 300.);
}

void checkBoundaries(int& failures) {
    const auto lower = silicateAtPressure(5.7e9, 2000.);
    const auto upper = silicateAtPressure(5.8e9, 2000.);
    requireSimulationCondition(
        failures, lower && upper && upper->densityKilogramsPerCubicMeter > lower->densityKilogramsPerCubicMeter,
        "SLB_21 reversal at 2000 K, 5.7 to 5.8 GPa must retain positive compressibility");
    requireSimulationCondition(failures,
                               !silicateAtPressure(0., 1999.) && !silicateAtPressure(-1., 4100.) &&
                                   !silicateAtPressure(140.e9 + 1., 4500.) && !silicateAtPressure(1.e9, 5501.),
                               "Reject unsupported partially molten, tensile and out-of-range states");
    requireSimulationCondition(failures,
                               !silicateAtEnergy(0., 1.e6, 0., 2000.) &&
                                   !silicateAtEnergy(3500., std::numeric_limits<double>::quiet_NaN(), 10.e9, 3000.) &&
                                   !silicateAtEnergy(3500., -1.e9, 10.e9, 3000.),
                               "No recovery from zero density, nonfinite energy or an impossible cold state");

    // At 3000 K the algebraic BM3 continuation has positive pressure
    // and bulk modulus even at 1 kg/m³, outside the liquid branch.
    requireSimulationCondition(failures, !silicateAtEnergy(1., 4149361.307, 0., 300.),
                               "Discard the spurious dilute BM3 root");
    for (double temperature : {2000., 2014.497, 5500.}) {
        const auto edge = silicateAtPressure(0., temperature);
        requireSimulationCondition(failures, edge.has_value(), "Surface liquid branch endpoints");
        if (edge) {
            checkTransport(failures, "Surface liquid branch, distant initial guess", 0., temperature,
                           edge->densityKilogramsPerCubicMeter, 140.e9, 300.);
        }
    }

    const auto boundaries = magma::meltingInterval(61.e9).value();
    for (double boundary : {boundaries.solidusKelvin, boundaries.liquidusKelvin}) {
        const auto below = silicateAtPressure(61.e9, boundary - 1.e-6);
        const auto above = silicateAtPressure(61.e9, boundary + 1.e-6);
        requireSimulationCondition(failures, below && above, "Both sides of the 61 GPa melting boundaries");
        if (below && above) {
            // 2 µK at less than 5 kJ/(kg K) bounds the energy difference.
            requireSimulationNear(failures, "Continuous energy through a phase boundary",
                                  below->internalEnergyJoulesPerKilogram, above->internalEnergyJoulesPerKilogram, .01,
                                  "J/kg");
        }
    }
}

} // namespace

int runSilicateThermodynamicsTests() {
    int failures = 0;
    checkReference(failures);
    checkBoundaries(failures);
    // #430 reproduction from seed 42, column 2681.
    checkTransport(failures, "750 m to 1000 km", 30223996.030028045, 3947.933519216198, 2026.645769774053,
                   29187705513.170853, 3658.8843817924458);
    checkTransport(failures, "1000 km to 750 m", 29187705513.170853, 3658.8843817924458, 3650.1904838062082,
                   30223996.030028045, 3947.933519216198);
    checkAcoustics(failures, "Liquid, 10.05 GPa and 3500 K", 10.05e9, 3500.);
    checkAcoustics(failures, "Crystals, 80.05 GPa and 3123 K", 80.05e9, 3123.);
    checkAcoustics(failures, "Mixture, 50.05 GPa and 3600 K", 50.05e9, 3600.);
    checkAcoustics(failures, "Hot mixture, 120.05 GPa and 4830 K", 120.05e9, 4830.);
    return failures;
}

} // namespace derivean::simulation::test
