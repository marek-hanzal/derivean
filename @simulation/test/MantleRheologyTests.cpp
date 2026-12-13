#include "SimulationTestSupport.hpp"
#include "mantle-rheology/fn/MantleRheology.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::mantleResponse;

void checkThermalLoading(int& failures) {
    // At 4000 kg/m³, 100 K gives a 0.3% deficit or 12 kg/m³.
    // The tolerances cover a few binary64 roundings in each product.
    for (const double fraction : {0., 0.4, 1.}) {
        for (const double contrast : {-100., 0., 100.}) {
            const auto context =
                std::format("Reference 2000 K, 4000 kg/m³, 10 m/s², contrast {} K, melt {}", contrast, fraction);
            const auto response = mantleResponse(2000. + contrast, fraction, 2000., 4000., 10., 2000.);
            if (!response) {
                requireSimulationCondition(failures, false, context.c_str());
                continue;
            }
            requireSimulationNear(failures, context.c_str(), response->expansivityPerKelvin, 3.e-5, 1.e-20, "1/K");
            requireSimulationNear(failures, context.c_str(), response->densityKilogramsPerCubicMeter,
                                  4000. - 0.12 * contrast, 2.e-12, "kg/m³");
            requireSimulationNear(failures, context.c_str(), response->buoyancyMetersPerSecondSquared,
                                  0.0003 * contrast, 2.e-17, "m/s²");
            if (contrast == 0.) {
                requireSimulationCondition(failures,
                                           response->buoyancyMetersPerSecondSquared == 0. &&
                                               response->densityKilogramsPerCubicMeter == 4000.,
                                           (context + " exact rest").c_str());
            }
        }
    }

    const auto warm = mantleResponse(std::nextafter(2000., 2001.), 0., 2000., 4000., 10., 2000.).value();
    requireSimulationCondition(failures,
                               warm.densityKilogramsPerCubicMeter == 4000. && warm.buoyancyMetersPerSecondSquared > 0.,
                               "One step above 2000 K still rises at 10 m/s² when the density rounds to 4000 kg/m³");
    const auto weightless = mantleResponse(1900., 0., 2000., 4000., 0., 2000.).value();
    requireSimulationCondition(
        failures, weightless.buoyancyMetersPerSecondSquared == 0. && weightless.densityKilogramsPerCubicMeter > 4000.,
        "Cooling by 100 K at zero gravity changes density with no acceleration");
}

void checkMeltWeakening(int& failures) {
    // Independent decimal reference at 45 and 80 digits using the logistic
    // identity z = 1 / (1 + exp(2 (0.4 - fraction) / 0.15)) and geometric
    // mean at 0.4. The steepest slope of ln(viscosity) is 177 per fraction.
    // Allow 1e-13 relative for rounded inputs and transcendental operations.
    constexpr std::array fractions{0., 0.25, 0.399999, 0.4, 0.400001, 0.55, 1.};
    constexpr std::array expected{7.753373107890244e20, 1.812728627903195e18, 3.162835951138915e9, 3.162277660168379e9,
                                  3.161719467745101e9,  5.516545524835189,    0.01017918606755842};
    for (std::size_t index = 0; index < fractions.size(); ++index) {
        const auto context = std::format("Viscosity at 2000 K, melt mass fraction {}", fractions[index]);
        const auto response = mantleResponse(2000., fractions[index], 2000., 4000., 10., 2000.);
        if (!response) {
            requireSimulationCondition(failures, false, context.c_str());
            continue;
        }
        requireSimulationNear(failures, context.c_str(), response->dynamicViscosityPascalSeconds, expected[index],
                              expected[index] * 1.e-13, "Pa s");
    }

    // Foley & Becker (2009), equation 5 with temperature divided by the
    // local solidus and the same independent log interpolation as above.
    const auto cold = mantleResponse(277., 0., 300., 4000., 10., 2000.).value();
    const auto solid = mantleResponse(1200., 0., 1200., 4000., 10., 2000.).value();
    requireSimulationNear(failures, "Cold rock, T / solidus = 277 / 2000", cold.dynamicViscosityPascalSeconds,
                          8.003155894141418e+23, 2.e11, "Pa s");
    requireSimulationNear(failures, "Warm rock, T / solidus = 0.6", solid.dynamicViscosityPascalSeconds,
                          7.676962383560561e+21, 2.e9, "Pa s");
    const auto onset = mantleResponse(std::nextafter(2000., 0.), 0., 2000., 4000., 10., 2000.).value();
    requireSimulationNear(failures, "Left limit at melting onset", onset.dynamicViscosityPascalSeconds,
                          expected.front(), 1.e8, "Pa s");
    requireSimulationNear(failures, "Cold lid at 277 K, reference 300 K, 10 m/s²", cold.buoyancyMetersPerSecondSquared,
                          -0.0069, 4.e-18, "m/s²");
}

void checkResponseDomain(int& failures) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    constexpr double maximum = std::numeric_limits<double>::max();
    for (const double invalid : {-1., infinity, -infinity, std::numeric_limits<double>::quiet_NaN()}) {
        const auto context = std::format("Reject {} in any mantle input", invalid);
        requireSimulationCondition(failures,
                                   !mantleResponse(invalid, 0., 2000., 4000., 10., 2000.) &&
                                       !mantleResponse(2000., invalid, 2000., 4000., 10., 2000.) &&
                                       !mantleResponse(2000., 0., invalid, 4000., 10., 2000.) &&
                                       !mantleResponse(2000., 0., 2000., invalid, 10., 2000.) &&
                                       !mantleResponse(2000., 0., 2000., 4000., invalid, 2000.) &&
                                       !mantleResponse(2000., 0., 2000., 4000., 10., invalid),
                                   context.c_str());
    }
    requireSimulationCondition(failures, mantleResponse(0., 0., 0., 4000., 0., 2000.).has_value(),
                               "Accept the dry silicate energy reference at 0 K");
    requireSimulationCondition(failures, !mantleResponse(2000., std::nextafter(1., 2.), 2000., 4000., 10., 2000.),
                               "Reject one step beyond full melt");
    requireSimulationCondition(failures,
                               !mantleResponse(2000., 0., 2000., 0., 10., 2000.) &&
                                   !mantleResponse(40000., 1., 2000., 4000., 10., 2000.),
                               "Reject zero reference density or negative density from a 38000 K contrast");
    requireSimulationCondition(failures,
                               !mantleResponse(1900., 0., 2000., maximum, 10., 2000.) &&
                                   !mantleResponse(1900., 0., 40000., 4000., maximum, 2000.),
                               "Reject overflow of density or buoyancy for finite inputs");
}

} // namespace

int runMantleRheologyTests() {
    int failures = 0;
    checkThermalLoading(failures);
    checkMeltWeakening(failures);
    checkResponseDomain(failures);
    return failures;
}

} // namespace derivean::simulation::test
