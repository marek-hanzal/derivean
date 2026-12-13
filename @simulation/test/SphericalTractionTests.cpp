#include "SimulationTestSupport.hpp"
#include "buoyancy-load/fn/SphericalTraction.hpp"
#include "planet/constant/PlanetConstants.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::referenceRadiiMeters;
using planet::sphericalTractionDepthMeters;
constexpr double coreMeters = referenceRadiiMeters[0];
constexpr double baseMeters = referenceRadiiMeters[3];
constexpr double invalid = std::numeric_limits<double>::quiet_NaN();

// Allow roundoff from the exponent (up to 67) and two weighted terms
// (absolute weights sum to about 110 at the shortest wavelength).
constexpr double relativeTolerance = 512. * std::numeric_limits<double>::epsilon();

double depth(double innerMeters, double outerMeters, double wave) {
    return sphericalTractionDepthMeters(innerMeters, outerMeters, coreMeters, baseMeters, wave).value_or(invalid);
}

void checkReaction(int& failures, double wave, const std::array<double, 3>& expectedMeters) {
    // Independent forced Stokes solve, 115 decimal digits. Propagate radial
    // and tangential speeds and stresses in log radius with a unit outward
    // force per volume in one layer. Set radial speed and shear to zero on
    // both boundaries. The opposite outer normal stress gives the depth.
    double totalMeters{};
    for (unsigned layer = 0; layer < expectedMeters.size(); ++layer) {
        const double measured = depth(referenceRadiiMeters[layer], referenceRadiiMeters[layer + 1], wave);
        const auto description = std::format("Free-slip reaction, wave {:.17g}, layer {}", wave, layer);
        requireSimulationNear(failures, description.c_str(), measured, expectedMeters[layer],
                              relativeTolerance * expectedMeters[layer], "m");
        totalMeters += measured;
    }
    const auto description = std::format("Partition of radial work, wave {:.17g}", wave);
    requireSimulationNear(failures, description.c_str(), totalMeters, depth(coreMeters, baseMeters, wave),
                          2. * relativeTolerance * totalMeters, "m");
}

void checkLimits(int& failures) {
    // Degree one has radial speed (1-C/r)/(1-C/B). Integrating with the
    // area factor gives (B-C)(2+C/B)/6 even if every radius is rescaled.
    for (double scale : {1.e-6, 1., 1.e6}) {
        const double core = scale * coreMeters;
        const double base = scale * baseMeters;
        const double expected = (base - core) * (2. + core / base) / 6.;
        const auto description = std::format("Degree one, core {} m, base {} m", core, base);
        requireSimulationNear(failures, description.c_str(),
                              sphericalTractionDepthMeters(core, base, core, base, std::sqrt(2.)).value_or(invalid),
                              expected, 32. * std::numeric_limits<double>::epsilon() * expected, "m");
    }

    // One representable step. At C the speed vanishes, so the first
    // nonzero work is quadratic in width. At B the integrand is unity.
    const double next = std::nextafter(coreMeters, baseMeters);
    const double previous = std::nextafter(baseMeters, coreMeters);
    constexpr double firstMeters = 1.4172882079165658e-50;
    requireSimulationNear(failures, "First interval above core, wave 110", depth(coreMeters, next, 110.), firstMeters,
                          relativeTolerance * firstMeters, "m");
    requireSimulationNear(failures, "Last interval below base, wave 110", depth(previous, baseMeters, 110.),
                          baseMeters - previous, relativeTolerance * (baseMeters - previous), "m");
}

void checkDomain(int& failures) {
    requireSimulationCondition(failures, depth(coreMeters, coreMeters, 0.) == 0., "Empty layer at core");
    requireSimulationCondition(failures, depth(baseMeters, baseMeters, 110.) == 0., "Empty layer at base");
    const auto reject = [&](double inner, double outer, double core, double base, double wave) {
        const auto description =
            std::format("Reject [{}, {}] m in [{}, {}] m, wave {}", inner, outer, core, base, wave);
        requireSimulationCondition(failures, !sphericalTractionDepthMeters(inner, outer, core, base, wave),
                                   description.c_str());
    };
    reject(1., 2., 0., 2., 0.);
    reject(1., 1., 1., 1., 0.);
    reject(2., 1., 1., 2., 1.);
    reject(std::nextafter(1., 0.), 2., 1., 2., 1.);
    reject(1., std::nextafter(2., 3.), 1., 2., 1.);
    reject(1., 2., 1., 2., -1.);
    reject(1., 2., 1., 2., std::nextafter(110., 111.));
    // Positive work, too small to represent in double precision.
    reject(1.e-10, 2.e-10, 1.e-10, 1., 110.);
    for (double number : {invalid, std::numeric_limits<double>::infinity()}) {
        reject(number, 2., 1., 2., 1.);
        reject(1., number, 1., 2., 1.);
        reject(1., 2., number, 2., 1.);
        reject(1., 2., 1., number, 1.);
        reject(1., 2., 1., 2., number);
    }
}

} // namespace

int runSphericalTractionTests() {
    int failures{};
    // Coalescing powers at degree 1/2, logarithmic integrals at 1 and 3.
    for (double wave : {0., 1.e-12}) {
        checkReaction(failures, wave, {190408.5116005852, 672319.0751202527, 273720.4973196531});
    }
    const auto checkNeighbors = [&](double degree, const std::array<double, 3>& expectedMeters) {
        const double center = std::sqrt(degree * (degree + 1.));
        for (double wave : {std::nextafter(center, 0.), center, std::nextafter(center, 110.)}) {
            checkReaction(failures, wave, expectedMeters);
        }
    };
    checkNeighbors(0.5, {198343.05793451663, 685189.291559866, 274671.0622511055});
    checkNeighbors(1., {209183.72923776438, 703398.9601550011, 276062.3989586557});
    checkNeighbors(3., {233242.85618466217, 761150.4336544713, 281849.8350253003});
    checkReaction(failures, std::sqrt(6.), {228899.91315312264, 740982.7271230638, 279270.19817952695});
    checkReaction(failures, 7.25, {137538.01302492546, 664034.3786280516, 282465.82034615474});
    checkReaction(failures, 110., {9.324176534414518e-8, 1693.0505247259875, 108564.87587976671});
    checkLimits(failures);
    checkDomain(failures);
    return failures;
}

} // namespace derivean::simulation::test
