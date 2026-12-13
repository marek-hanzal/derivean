#include "SimulationTestSupport.hpp"
#include "mantle-mixing/fn/MixingDiffusivity.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <tuple>

namespace derivean::simulation::test {
namespace {

using planet::mixingDiffusivitySquareMetersPerSecond;

// Cover rounding in both the dimensional formula and the independent reference.
// Use relative error even for the first representable unstable temperature.
constexpr double relativeTolerance = 16. * std::numeric_limits<double>::epsilon();

void checkThermalOnset(int& failures) {
    // At 32 m mixing length and 1 m²/s kinematic viscosity these inputs
    // give Stokes diffusivity Delta T / 8 and inertial diffusivity
    // 3 sqrt(Delta T) / 8 in m²/s. Both equal 9/8 at a 9 K drop.
    const auto evaluate = [](double lowerKelvin) {
        return mixingDiffusivitySquareMetersPerSecond(lowerKelvin, 2000., 128., 32., 9., 4096., 1. / 32768., 4096.);
    };
    for (double lowerKelvin : {1900., std::nextafter(2000., 0.), 2000.}) {
        const auto inputs = std::format("Lower {} K, upper 2000 K, stable or neutral, no overturn", lowerKelvin);
        requireSimulationCondition(failures, evaluate(lowerKelvin) == 0., inputs.c_str());
    }
    for (double lowerKelvin : {std::nextafter(2000., 2001.), 2001., std::nextafter(2009., 2008.), 2009.,
                               std::nextafter(2009., 2010.), 2016., 2036.}) {
        const double dropKelvin = lowerKelvin - 2000.;
        const double expected = dropKelvin <= 9. ? dropKelvin / 8. : 3. * std::sqrt(dropKelvin) / 8.;
        const auto inputs = std::format("Lower {} K, upper 2000 K, critical drop 9 K", lowerKelvin);
        requireSimulationNear(failures, inputs.c_str(), evaluate(lowerKelvin).value_or(-1.), expected,
                              relativeTolerance * expected, "m²/s");
    }
}

void checkViscosityContrast(int& failures) {
    // With the same 9 K drop, 4096 Pa s is the crossover for 4096 kg/m³.
    // The inverse viscosity response above it must survive a cold, stiff lid.
    for (double viscosity : {1.e-200, 1.e-4, std::nextafter(4096., 0.), 4096., std::nextafter(4096., 8192.), 8192.,
                             1.e21, 1.e30, 1.e200}) {
        const auto actual =
            mixingDiffusivitySquareMetersPerSecond(2009., 2000., 128., 32., 9., 4096., 1. / 32768., viscosity);
        const double expected = viscosity <= 4096. ? 1.125 : 4608. / viscosity;
        const auto inputs = std::format("9 K drop, 32 m mixing length, viscosity {} Pa s", viscosity);
        requireSimulationNear(failures, inputs.c_str(), actual.value_or(-1.), expected, relativeTolerance * expected,
                              "m²/s");
    }
}

void checkDimensionlessTransport(int& failures) {
    // Lebrun et al. (2013), section 2.2, equation 1, applied over the
    // mixing length at the local gradient. Bower et al. (2018), equations
    // 5–8, give the Peclet number from Rayleigh and Prandtl numbers.
    constexpr double thermalDiffusivity = 1.e-6;
    for (double lengthMeters : {50'000., 100'000.}) {
        for (double viscosity : {0.1, 1.e9, 1.e10, 1.e21}) {
            const double kinematicViscosity = viscosity / 4000.;
            const double prandtl = kinematicViscosity / thermalDiffusivity;
            const double dropKelvin = 100. * lengthMeters / 200'000.;
            const double rayleigh =
                3.e-5 * 10. * dropKelvin * std::pow(lengthMeters, 3) / (thermalDiffusivity * kinematicViscosity);
            const double reynolds = rayleigh / (18. * prandtl);
            const double expected = reynolds > 9. / 8. ? std::sqrt(rayleigh * prandtl) / 4. : rayleigh / 18.;
            const auto actual = mixingDiffusivitySquareMetersPerSecond(2100., 2000., 200'000., lengthMeters, 10., 4000.,
                                                                       3.e-5, viscosity);
            const auto inputs =
                std::format("100 K over 200 km, mixing length {} m, viscosity {} Pa s, Rayleigh {}, Prandtl {}",
                            lengthMeters, viscosity, rayleigh, prandtl);
            requireSimulationNear(failures, inputs.c_str(), actual.value_or(-1.) / thermalDiffusivity, expected,
                                  relativeTolerance * expected, "Peclet");
        }
    }
}

// Steady plane layer with unit height, temperature drop and molecular
// diffusivity. In these units gravity times expansivity is Rayleigh times
// Prandtl. Integrate over half the layer by symmetry. Quadrature spacing
// samples the continuous law and imposes no extra cap on mixing length.
double layerTemperatureDrop(double rayleigh, double nusselt, int samples) {
    constexpr double prandtl = 4.38;
    double sum = 0.;
    for (int sample = 0; sample < samples; ++sample) {
        const double wallDistance = (sample + 0.5) / (2. * samples);
        // Solve Nusselt = gradient * (1 + Peclet) at the midpoint.
        double lower = 0.;
        double upper = nusselt;
        for (int iteration = 0; iteration < 48; ++iteration) {
            const double gradient = (lower + upper) / 2.;
            const auto peclet = mixingDiffusivitySquareMetersPerSecond(gradient, 0., 1., wallDistance,
                                                                       rayleigh * prandtl, 1., 1., prandtl);
            if (!peclet) {
                return std::numeric_limits<double>::quiet_NaN();
            }
            if (gradient * (1. + *peclet) < nusselt) {
                lower = gradient;
            } else {
                upper = gradient;
            }
        }
        sum += (lower + upper) / 2.;
    }
    return sum / samples;
}

void checkLayerFlux(int& failures) {
    // Independent flux targets from solving the viscous quadratic and
    // inertial cubic separately, Simpson integration split at Reynolds
    // number 9/8 with 8192 panels per regime. Compare water measurements
    // from Funfschilling et al. (2005), Table 3 run 1 point 5 and Table 2
    // points 1 and 9. The 20–25% deficit is model error, outside the
    // numerical check on the temperature drop.
    const auto check = [&](double rayleigh, double referenceNusselt, double measuredNusselt) {
        const auto inputs = std::format("Rayleigh {}, Prandtl 4.38, model Nusselt {}, water measurement {}", rayleigh,
                                        referenceNusselt, measuredNusselt);
        // Midpoint refinement from 8192 to 32768 samples changes the
        // integrated drop by less than two parts per million.
        requireSimulationNear(failures, inputs.c_str(), layerTemperatureDrop(rayleigh, referenceNusselt, 8192), 1.,
                              2.e-6, "normalized temperature drop");
    };
    check(4.764e7, 20.08923470, 26.94);
    check(1.13e9, 52.80449430, 66.6);
    check(6.68e9, 92.05267913, 114.5);
}

void checkInputs(int& failures) {
    constexpr std::array inputs{2100., 2000., 200'000., 100'000., 10., 4000., 3.e-5, 0.1};
    constexpr std::array names{"lower temperature", "upper temperature", "distance",    "mixing length",
                               "gravity",           "density",           "expansivity", "viscosity"};
    for (std::size_t index = 0; index < inputs.size(); ++index) {
        auto changed = inputs;
        for (double invalid :
             {-1., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
            changed[index] = invalid;
            const auto reason = std::format("Reject {} of {}", names[index], invalid);
            requireSimulationCondition(failures, !std::apply(mixingDiffusivitySquareMetersPerSecond, changed),
                                       reason.c_str());
        }
    }
    for (const auto index : {2, 5, 7}) {
        auto changed = inputs;
        changed[index] = 0.;
        const auto reason = std::format("Reject zero {}", names[index]);
        requireSimulationCondition(failures, !std::apply(mixingDiffusivitySquareMetersPerSecond, changed),
                                   reason.c_str());
    }
    for (const auto index : {3, 4, 6}) {
        auto changed = inputs;
        changed[index] = 0.;
        const auto reason = std::format("Zero {} gives no mixing", names[index]);
        requireSimulationCondition(failures, std::apply(mixingDiffusivitySquareMetersPerSecond, changed) == 0.,
                                   reason.c_str());
    }
    requireSimulationCondition(failures,
                               !mixingDiffusivitySquareMetersPerSecond(2000., 2100., 1., 1., 10., 4000., 3.e-5, 0.),
                               "Stable gradient cannot mask invalid viscosity");
    requireSimulationCondition(
        failures, !mixingDiffusivitySquareMetersPerSecond(2100., 2000., 1.e200, 1.e200, 10., 4000., 3.e-5, 1.),
        "Reject unrepresentable diffusivity");
}

} // namespace

int runMantleMixingTests() {
    int failures = 0;
    checkThermalOnset(failures);
    checkViscosityContrast(failures);
    checkDimensionlessTransport(failures);
    checkLayerFlux(failures);
    checkInputs(failures);
    return failures;
}

} // namespace derivean::simulation::test
