#include "SimulationTestSupport.hpp"
#include "layered-relaxation/fn/LayeredResponse.hpp"
#include "planet/constant/PlanetConstants.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <optional>
#include <string>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr double surfaceWeight = 42'765.41;
constexpr double basalWeight = 944.453;
constexpr double gravity = 9.82030;
constexpr double rounding = std::numeric_limits<double>::epsilon();

LayeredResponse responseAt(double depth, double upperViscosity, double basalViscosity, double seconds,
                           double connectedFraction, double surface = surfaceWeight, double base = basalWeight) {
    const double waveNumber = 64. * depth / planetReferenceRadiusMeters;
    return layeredResponse(layeredMode(depth), 2. * upperViscosity, 2. * basalViscosity, waveNumber,
                           1. / std::sqrt(gravity * waveNumber), surface, base, seconds, connectedFraction)
        .value();
}

// Allow rounding of the normalized polynomials, eigensystem and divided
// difference. Compare each excess at its own scale, even below 1e-30.
void compare(int& failures, const std::string& inputs, double actual, double expected, const char* unit) {
    requireSimulationNear(failures, inputs.c_str(), actual, expected, 32. * rounding * std::abs(expected), unit);
}

// Independent 100-decimal Stokes stress propagation as in the relief
// contract. Integrate each unit load by the upper-right block of
// exp([ -F K, F/2 ; 0, 0 ] * seconds / drag) divided by seconds.
// For capped modes project onto orthonormal eigenvectors of sqrt(K) F sqrt(K)
// and clip each displacement there. Repeated at 160 decimals.
void checkPressures(int& failures, double depth, double upperViscosity, double basalViscosity, double seconds,
                    double connectedFraction, LayeredResponse reference, double surface = surfaceWeight,
                    double base = basalWeight) {
    const auto response = responseAt(depth, upperViscosity, basalViscosity, seconds, connectedFraction, surface, base);
    const auto inputs = std::format("kD={}, {} over {} Pa s, {} s, connected {}, weights {} and {} Pa/m", depth,
                                    upperViscosity, basalViscosity, seconds, connectedFraction, surface, base);
    constexpr double load = 1.e6;
    compare(failures, inputs + ", surface 1 MPa, upper stock", response.upperMetersPerPascalSecond * load,
            reference.upperMetersPerPascalSecond * load, "m/s");
    compare(failures, inputs + ", surface 1 MPa, basal stock", response.commonMetersPerPascalSecond * load,
            reference.commonMetersPerPascalSecond * load, "m/s");
    compare(failures, inputs + ", base 1 MPa, upper stock", -response.basalMetersPerPascalSecond * load,
            -reference.basalMetersPerPascalSecond * load, "m/s");
    // Pure basal loading can involve cancellation between the two terms.
    const double expected = (reference.commonMetersPerPascalSecond + reference.basalMetersPerPascalSecond) * load;
    const double scale =
        (reference.commonMetersPerPascalSecond + std::abs(reference.basalMetersPerPascalSecond)) * load;
    requireSimulationNear(failures, (inputs + ", base 1 MPa, basal stock").c_str(),
                          (response.commonMetersPerPascalSecond + response.basalMetersPerPascalSecond) * load, expected,
                          32. * rounding * scale, "m/s");
}

void checkViscosities(int& failures) {
    // At 7/64 a basal load previously gave exactly zero upper transfer.
    checkPressures(failures, 7. / 64., 6.52e23, 0.0102, 0.125, 1.,
                   {9.54245161273079707e-21, 9.54245161289083813e-21, 1.60411750766550625e-15});
    checkPressures(failures, 1. / 64., 6.52e23, 0.0102, 0., 1.,
                   {9.54245350764562735e-21, 9.54245350764562735e-21, 3.8424868980506642e-12});
    checkPressures(failures, 1. / 64., 6.52e23, 0.0102, 0.125, 1.,
                   {9.54245331596579418e-21, 9.54245369932546002e-21, 3.84248681738025796e-12});
    checkPressures(failures, 1. / 64., 0.0102, 6.52e23, 0.125, 1.,
                   {1.45145053683968844e-8, 1.78308594974090453e-32, 8.93148784008678593e-29});
    // Gravity time controls both modes in melt.
    checkPressures(failures, 42. / 64., 0.01, 0.02, 1., 1.,
                   {2.11437479386568051e-8, 7.31028357654430603e-9, 7.13289695774668274e-8});
    // A very deep test layer makes the rates coincide to binary64 precision.
    checkPressures(failures, 64., 1.e21, 1.e21, 1.e11, 1.,
                   {3.88250774377255386e-19, 1.94125387188627693e-19, 4.04113314939366724e-45}, 40'000., 80'000.);
}

void checkConnection(int& failures) {
    // With only one mode capped, interpolating after evolution would give
    // the wrong answer for the partially connected wall.
    checkPressures(failures, 42. / 64., 1.e21, 1.e21, 1.e11, 0.,
                   {2.02398812672652056e-18, -1.73911418743899563e-18, 1.23561547089973197e-17});
    checkPressures(failures, 42. / 64., 1.e21, 1.e21, 1.e11, 0.5,
                   {2.06558797541916194e-18, 1.80961257521182078e-18, 1.23148581687332127e-17});
    checkPressures(failures, 42. / 64., 1.e21, 1.e21, 1.e11, 1.,
                   {2.10731104117112022e-18, 5.35572282642386737e-18, 1.22734419727168235e-17});
    checkPressures(failures, 1. / 64., 6.52e23, 0.0102, 2.e14, 0.,
                   {1.77549000865086002e-29, -1.77549000424159819e-29, 7.14941612279757287e-21});
    checkPressures(failures, 1. / 64., 0.0102, 6.52e23, 2.e14, 0.,
                   {7.3073074711548422e-21, -4.49654508823288111e-41, 4.49654508823288111e-41});
    // The two excesses almost cancel at half connection beneath a thin lid.
    checkPressures(failures, 1. / 64., 6.52e23, 0.0102, 0., 0.5,
                   {9.54245350764562735e-21, 1.18488912435378945e-29, 3.8424868980506642e-12});
    checkPressures(failures, 1. / 64., 6.52e23, 0.0102, 0.125, 0.5,
                   {9.54245331163704119e-21, 2.07857476917688525e-28, 3.84248681738025796e-12});
    for (double fraction : {0., 0.5, 1.}) {
        for (double seconds : {0., 0.125, 1.e11, 1.e15}) {
            const auto response = responseAt(42. / 64., 1.e21, 1.e21, seconds, fraction);
            const double common = response.commonMetersPerPascalSecond;
            const double upper = response.upperMetersPerPascalSecond;
            const double basal = response.basalMetersPerPascalSecond;
            const auto inputs = std::format("Connected {}, {} s", fraction, seconds);
            requireSimulationCondition(failures, common >= 0. && upper + basal > 0. && upper + common > 0.,
                                       (inputs + ", positive stock and surface response").c_str());
            const double determinant = (upper + common) * (basal + common) - common * common;
            if (fraction == 0.) {
                // Both products round at the scale of common squared.
                requireSimulationNear(failures, (inputs + ", one independent mode").c_str(), determinant, 0.,
                                      8. * rounding * common * common, "m²/(Pa s)²");
            } else {
                requireSimulationCondition(failures, determinant > 0., (inputs + ", strictly dissipative").c_str());
            }
        }
    }
}

void checkLimits(int& failures) {
    // Crameri et al. (9-11), Eksinchol et al. Appendix A (2) for the
    // half-space. A pressure imposed at the base is still admissible at
    // zero density contrast, with no restoring force on that interface.
    constexpr double waveNumber = 42. / planetReferenceRadiusMeters;
    constexpr double depth = 42. / 64.;
    constexpr double viscositySum = 2.e21;
    constexpr double relaxationSeconds = waveNumber * viscositySum / surfaceWeight;
    const double share = (1. + depth) * std::exp(-depth);
    for (double seconds : {-0., std::numeric_limits<double>::denorm_min(), 0.125, 0.13 * relaxationSeconds,
                           0.14 * relaxationSeconds, 1.e15}) {
        const auto response = layeredResponse(layeredMode(depth), viscositySum, viscositySum, waveNumber,
                                              1. / std::sqrt(gravity * waveNumber), surfaceWeight, 0., seconds)
                                  .value();
        const double fraction = std::min(-0.5 * std::expm1(-seconds / relaxationSeconds), 1. / 16.);
        const double expected = (fraction == 0. ? 0.5 / relaxationSeconds : fraction / seconds) / surfaceWeight;
        const auto inputs = std::format("Uniform half-space, {} s", seconds);
        compare(failures, inputs + ", surface",
                response.upperMetersPerPascalSecond + response.commonMetersPerPascalSecond, expected, "m/(Pa s)");
        compare(failures, inputs + ", base", response.commonMetersPerPascalSecond, share * expected, "m/(Pa s)");
    }
    checkPressures(failures, 24. / 64., 1.e21, 1.3e20, 1.e12, 1.,
                   {1.7732864336744163e-20, 1.05472910293817293e-17, 1.44372862989422428e-18}, surfaceWeight, 0.);
    constexpr double longStep = 1.e15;
    const auto capped = responseAt(24. / 64., 1.e21, 1.3e20, longStep, 1.);
    requireSimulationCondition(failures, capped.commonMetersPerPascalSecond == 0., "Both modes capped at 1e15 s");
    compare(failures, "Surface limit", capped.upperMetersPerPascalSecond * longStep * surfaceWeight, 1. / 16., "1");
    compare(failures, "Base limit", capped.basalMetersPerPascalSecond * longStep * basalWeight, 1. / 16., "1");
}

void checkRejection(int& failures) {
    const auto mode = layeredMode(42. / 64.);
    const double infinity = std::numeric_limits<double>::infinity();
    const double undefined = std::numeric_limits<double>::quiet_NaN();
    for (double invalid : {0., -1., infinity, undefined}) {
        const auto reject = [&](const char* field, std::optional<LayeredResponse> result) {
            const auto label = std::format("Reject {} = {}", field, invalid);
            requireSimulationCondition(failures, !result, label.c_str());
        };
        reject("upper viscosity sum", layeredResponse(mode, invalid, 1., 1., 1., 1., 1., 1.));
        reject("basal viscosity sum", layeredResponse(mode, 1., invalid, 1., 1., 1., 1., 1.));
        reject("wave number", layeredResponse(mode, 1., 1., invalid, 1., 1., 1., 1.));
        reject("gravity time", layeredResponse(mode, 1., 1., 1., invalid, 1., 1., 1.));
        reject("surface weight", layeredResponse(mode, 1., 1., 1., 1., invalid, 1., 1.));
        if (invalid != 0.) {
            reject("basal weight", layeredResponse(mode, 1., 1., 1., 1., 1., invalid, 1.));
            reject("seconds", layeredResponse(mode, 1., 1., 1., 1., 1., 1., invalid));
            reject("connected fraction", layeredResponse(mode, 1., 1., 1., 1., 1., 1., 1., invalid));
        }
    }
    requireSimulationCondition(failures, !layeredResponse(mode, 1., 1., 1., 1., 1., 1., 1., 1. + rounding),
                               "Reject connected fraction over one");
    requireSimulationCondition(failures,
                               !layeredResponse({}, 1., 1., 1., 1., 1., 1., 1.) &&
                                   !layeredResponse(layeredMode(0.), 1., 1., 1., 1., 1., 1., 1.) &&
                                   !layeredResponse(layeredMode(-1.), 1., 1., 1., 1., 1., 1., 1.),
                               "Reject missing or nonpositive scaled depth");
}

} // namespace

int runLayeredResponseTests() {
    int failures{};
    checkViscosities(failures);
    checkConnection(failures);
    checkLimits(failures);
    checkRejection(failures);
    return failures;
}

} // namespace derivean::simulation::test
