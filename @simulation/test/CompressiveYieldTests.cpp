#include "SimulationTestSupport.hpp"
#include "compressive-yield/fn/CompressiveYield.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::compressiveYield;

double drivingForceNewtonsPerMeter(double compressionPascals, const planet::CompressiveYield& section) {
    return compressionPascals * section.depthMeters - section.resistanceNewtonsPerMeter;
}

void checkOnset(int& failures) {
    // At half contact, the surface resists 1.25 MPa in shear.
    for (const double compression : {-35.e6, 0., std::nextafter(2.5e6, 0.), 2.5e6}) {
        const auto section = compressiveYield(compression, 0.5, 150000., 65000.).value();
        const auto context =
            std::format("{} Pa compression, half contact, 150 km, 65000 Pa/m, no failure", compression);
        requireSimulationCondition(failures, section.depthMeters == 0. && section.resistanceNewtonsPerMeter == 0.,
                                   context.c_str());
    }
    const double above = std::nextafter(2.5e6, 3.e6);
    const auto first = compressiveYield(above, 0.5, 150000., 65000.).value();
    // Twice the shear strength increases by 1000 Pa/m. Allow four binary64
    // rounding steps in the inversion of the first representable excess.
    requireSimulationNear(failures, "One spacing above 2.5 MPa, half contact, 150 km, 65000 Pa/m", first.depthMeters,
                          (above - 2.5e6) / 1000., 4.e-28, "m");

    // One spacing above the rounded surface limit at 3.5% contact.
    // The true resistance is strictly below the applied force. They can
    // round to the same value and a fused subtraction can then be negative.
    constexpr double compression = 175000.00000000006;
    const auto marginal = compressiveYield(compression, 0.035, 166666.66667, 43123.56789).value();
    const double applied = compression * marginal.depthMeters;
    const double remaining = std::fma(compression, marginal.depthMeters, -marginal.resistanceNewtonsPerMeter);
    const auto context = std::format("175000.00000000006 Pa, 0.035 contact, 166666.66667 m, 43123.56789 Pa/m, "
                                     "expected positive drive within one spacing, fused {} N/m, separate {} N/m",
                                     remaining, applied - marginal.resistanceNewtonsPerMeter);
    requireSimulationCondition(failures,
                               remaining > 0. && marginal.resistanceNewtonsPerMeter < applied &&
                                   marginal.resistanceNewtonsPerMeter >= std::nextafter(applied, 0.),
                               context.c_str());

    const auto disconnected = compressiveYield(25.e6, 0., 100000., 65000.).value();
    requireSimulationCondition(failures, disconnected.depthMeters == 0. && disconnected.resistanceNewtonsPerMeter == 0.,
                               "25 MPa, 100 km, 65000 Pa/m, no connected framework");
    const auto lastContact = compressiveYield(25.e6, 0x1p-52, 100000., 65000.).value();
    requireSimulationCondition(failures,
                               lastContact.depthMeters == 100000. && lastContact.resistanceNewtonsPerMeter > 0.,
                               "Fixed 25 MPa, contact 2^-52, 65000 Pa/m, all 100 km still connected and overloaded");
    // When the transmitted load falls with the connected area, the yielded
    // depth stays fixed and both forces vanish with that area.
    for (const double fraction : {1., 0.5, 0x1p-52}) {
        const auto section = compressiveYield(25.e6 * fraction, fraction, 100000., 65000.).value();
        const auto context = std::format("25 MPa times contact {}, 100 km, 65000 Pa/m", fraction);
        // Full contact gives 2.5 to 12.5 MPa over 10 km. Allow 1e-15
        // relative for the depth inversion, integration and subtraction.
        requireSimulationNear(failures, context.c_str(), section.depthMeters, 10000., 1.e-11, "m");
        requireSimulationNear(failures, context.c_str(), section.resistanceNewtonsPerMeter, 150.e9 * fraction,
                              1.5e-4 * fraction, "N/m");
        requireSimulationNear(failures, context.c_str(), drivingForceNewtonsPerMeter(25.e6 * fraction, section),
                              100.e9 * fraction, 1.e-4 * fraction, "N/m");
    }
}

void checkThickness(int& failures) {
    // In the first 4 km the shear limit climbs from 2.5 to 6.5 MPa.
    // These integer endpoint stresses, lengths and products are exact.
    const auto thin = compressiveYield(25.e6, 1., 4000., 65000.).value();
    requireSimulationCondition(failures, thin.depthMeters == 4000. && thin.resistanceNewtonsPerMeter == 36.e9,
                               "25 MPa, full contact, 65000 Pa/m, all 4000 m fail with 36 GN/m resistance");
    const auto uniform = compressiveYield(25.e6, 1., 4000., 0.).value();
    requireSimulationCondition(failures, uniform.depthMeters == 4000. && uniform.resistanceNewtonsPerMeter == 20.e9,
                               "25 MPa, full contact, 0 Pa/m, all 4000 m fail with 20 GN/m resistance");

    // Independent decimal evaluation. The trial shear reaches the limit
    // at 481531979.5 Pa overburden. The excess is a triangle of height
    // 14816368.6 Pa. Allow 1e-15 relative for conversion and arithmetic.
    const auto loaded = compressiveYield(19816368.6, 1., 99546.875, 4354.795745 * 9.820302).value();
    constexpr auto context = "19.8163686 MPa, full contact, 99546.875 m, 4354.795745 kg/m³, 9.820302 m/s²";
    requireSimulationNear(failures, context, loaded.depthMeters, 11259.847307879011, 1.13e-11, "m");
    requireSimulationNear(failures, context, loaded.resistanceNewtonsPerMeter, 139714260586.02161, 1.4e-4, "N/m");
    requireSimulationNear(failures, context, drivingForceNewtonsPerMeter(19816368.6, loaded), 83415024046.62656, 8.4e-5,
                          "N/m");
}

void checkPlateau(int& failures) {
    // Half contact puts the plateau at 50 MPa of shear. It starts at
    // 6.3375 GPa / (65000 Pa/m) = 97500 m and extends for another 52500 m.
    constexpr double threshold = 100.e6;
    const double below = std::nextafter(threshold, 0.);
    const double above = std::nextafter(threshold, 200.e6);
    for (const double compression : {below, threshold, above}) {
        const auto section = compressiveYield(compression, 0.5, 150000., 65000.).value();
        const auto context = std::format("{} Pa compression, half contact, 150 km, 65000 Pa/m", compression);
        // The last spacing below the plateau is 1.49e-11 m of depth.
        // On either side the extra load is at most 0.00224 N/m over
        // 150 km. Allow that and four spacings of the gross load.
        requireSimulationNear(failures, context.c_str(), section.depthMeters, compression == above ? 150000. : 97500.,
                              3.e-11, "m");
        requireSimulationNear(failures, context.c_str(), section.resistanceNewtonsPerMeter,
                              compression == above ? 10246875000000. : 4996875000000., 0.011, "N/m");
        requireSimulationNear(failures, context.c_str(), drivingForceNewtonsPerMeter(compression, section),
                              4753125000000., 0.011, "N/m");
    }
}

void checkDepthQuadrature(int& failures) {
    // Sample the local S08 law across the entire column at fixed 20% melt.
    // Integrate positive excess directly, without solving for either depth.
    for (const double compression : {35.e6, 130.e6}) {
        const auto section = compressiveYield(compression, 0.5, 150000., 65000.).value();
        for (const int count : {256, 4096}) {
            const double widthMeters = 150000. / count;
            double sumPascals = 0.;
            for (int index = 0; index < count; ++index) {
                const double pressure = 65000. * (index + 0.5) * widthMeters;
                const auto strength = planet::silicateStrength({1520., 0.2, 1400., 2000.}, pressure, 0.).value();
                sumPascals += std::max(0., compression - 2. * strength.shearStrengthPascals);
            }
            // Midpoint integration is exact except for one bend where the
            // slope changes by 1000 Pa/m. The missed triangle spans at most
            // half a strip, with area at most 1000 times width squared / 8.
            const auto context =
                std::format("{} Pa, half contact, 150 km, 65000 Pa/m, {} midpoints", compression, count);
            requireSimulationNear(failures, context.c_str(), drivingForceNewtonsPerMeter(compression, section),
                                  sumPascals * widthMeters, 1000. * widthMeters * widthMeters / 8., "N/m");
        }
    }
}

void checkDomain(int& failures) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (const double invalid : {-infinity, infinity, std::numeric_limits<double>::quiet_NaN()}) {
        const auto context = std::format("Reject {} in any input, even with no load", invalid);
        requireSimulationCondition(failures,
                                   !compressiveYield(invalid, 1., 1., 1.) && !compressiveYield(0., invalid, 1., 1.) &&
                                       !compressiveYield(0., 1., invalid, 1.) && !compressiveYield(0., 1., 1., invalid),
                                   context.c_str());
    }
    requireSimulationCondition(failures,
                               !compressiveYield(0., -0.1, 1., 1.) &&
                                   !compressiveYield(0., std::nextafter(1., 2.), 1., 1.) &&
                                   !compressiveYield(0., 1., 0., 1.) && !compressiveYield(0., 1., -1., 1.) &&
                                   !compressiveYield(0., 1., 1., -1.),
                               "Reject contact outside [0,1], nonpositive thickness or negative gradient");
    requireSimulationCondition(failures,
                               compressiveYield(25.e6, 1., 1.e6, 140000.) &&
                                   !compressiveYield(25.e6, 1., 1.e6, std::nextafter(140000., infinity)),
                               "25 MPa, full contact, 1000 km, validate the entire profile through 140 GPa");
    requireSimulationCondition(failures, !compressiveYield(std::numeric_limits<double>::max(), 1., 2., 1.),
                               "Reject overflow of horizontal force per unit width from finite compression");
}

} // namespace

int runCompressiveYieldTests() {
    int failures = 0;
    checkOnset(failures);
    checkThickness(failures);
    checkPlateau(failures);
    checkDepthQuadrature(failures);
    checkDomain(failures);
    return failures;
}

} // namespace derivean::simulation::test
