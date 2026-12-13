#include "SimulationTestSupport.hpp"
#include "layered-relaxation/fn/LayeredResponse.hpp"
#include "layered-relaxation/fn/SlipResponse.hpp"
#include "planet/constant/PlanetConstants.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <string>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr double surfaceWeight = 42'765.41;
constexpr double basalWeight = 944.453;
constexpr double rounding = std::numeric_limits<double>::epsilon();

// Allow for rounding in the mode, both rates and the divided difference.
// Each coefficient has its own scale, even when the common flow dominates.
void compare(int& failures, const std::string& inputs, double actual, double expected) {
    requireSimulationNear(failures, inputs.c_str(), actual, expected, 32. * rounding * std::abs(expected), "m/(Pa s)");
}

// Independent reference, repeated at 110 and 160 decimal digits. Propagate
// [vertical speed, horizontal speed, shear, normal stress] through the lid.
// Solve six boundary equations including both decaying substrate coefficients
// for each unit load. Integrate the resulting system using the upper right
// block of exp([ -F K, F ; 0, 0 ] T/d) divided by T, or F/d at zero time.
// Read the common term from the propagated initial surface displacement
// to resolve its exponentially small tail.
void compareBoundarySolution(int& failures, double depth, double upperViscosity, double basalViscosity, double seconds,
                             LayeredResponse reference, double surface = surfaceWeight, double base = basalWeight) {
    const double waveNumber = 64. * depth / planetReferenceRadiusMeters;
    const auto response = slipResponse(layeredMode(depth), 2. * upperViscosity, 2. * basalViscosity, waveNumber,
                                       1. / std::sqrt(9.82030 * waveNumber), surface, base, seconds);
    const auto inputs = std::format("Slip kD={}, {} over {} Pa s, {} s, weights {} and {} Pa/m", depth, upperViscosity,
                                    basalViscosity, seconds, surface, base);
    requireSimulationCondition(failures, response.has_value(), inputs.c_str());
    if (!response) {
        return;
    }
    compare(failures, inputs + ", thickness from surface load", response->upperMetersPerPascalSecond,
            reference.upperMetersPerPascalSecond);
    compare(failures, inputs + ", thickness from basal load", -response->basalMetersPerPascalSecond,
            -reference.basalMetersPerPascalSecond);
    compare(failures, inputs + ", base from surface load", response->commonMetersPerPascalSecond,
            reference.commonMetersPerPascalSecond);
}

void checkBoundarySolutions(int& failures) {
    compareBoundarySolution(failures, 1. / 64., 6.52e23, 0.0102, 0.,
                            {1.9084907015291255e-20, 1.9084907015291255e-20, 7.684973796101328e-12});
    compareBoundarySolution(failures, 1. / 64., 6.52e23, 0.0102, 0.125,
                            {1.9084906631931587e-20, 1.908490739865092e-20, 7.684973634760515e-12});
    constexpr double intervalSeconds = 8'919'400. * 31'557'600.;
    compareBoundarySolution(failures, std::sqrt(6.) / 64., 6.52e23, 0.0102, intervalSeconds,
                            {8.2067378439151375e-22, 3.716029283113532e-20, 8.047654461517371e-20});
    compareBoundarySolution(failures, 42. / 64., 4.7e23, 0.0102, intervalSeconds,
                            {1.6755576963402683e-21, 5.073322801879043e-20, 7.965179040722584e-20});
    // Gravity time dominates in melt, including a hot surface over a cold substrate.
    compareBoundarySolution(failures, 42. / 64., 0.0102, 0.0102, 400.,
                            {1.4362884641209583e-8, 2.5104904306212308e-8, 4.1074496506963884e-8});
    compareBoundarySolution(failures, 1. / 64., 0.0102, 6.52e23, 0.125,
                            {2.9029010736793764e-8, 4.510851254148816e-36, 5.812925824238431e-32});
    compareBoundarySolution(failures, 42. / 64., 1.e21, 1.e21, 1.e11,
                            {1.9904267973121685e-17, 3.787637927946281e-18, 5.895822298854548e-17});
    compareBoundarySolution(failures, 24. / 64., 1.e21, 1.3e20, 1.e12,
                            {5.744585033279012e-19, 2.3724048903424265e-17, 2.2808925404367592e-17}, surfaceWeight, 0.);
    compareBoundarySolution(failures, 3., 1.e18, 1.e20, 1.e10,
                            {2.3266479462190548e-15, 1.548679464283272e-16, 9.253526266646009e-18});
    // The two rates round together. The common response is still nonzero.
    compareBoundarySolution(failures, 64., 1.e21, 1.e21, 1.e11,
                            {7.765015487545108e-19, 3.882507743772554e-19, 8.082266298787335e-45}, 40'000., 80'000.);
    compareBoundarySolution(failures, 1.e-6, 1.e18, 1.e24, 1.e-7,
                            {2.4886718749999998e-14, 2.6486704108840282e-30, 4.9773437499999995e-14});
    compareBoundarySolution(failures, 0.25, 1.e21, 1.e19, 5.e13,
                            {3.195432055438153e-19, 1.4459876637262603e-17, 1.4492820567255031e-19});
}

void checkFreeFilm(int& failures) {
    // Bertin et al. (3a,b) after removing the capillary weight. In the
    // limit of negligible substrate viscosity both shear laws must agree.
    constexpr double depth = 1.;
    constexpr double viscositySum = 2.e21;
    constexpr double waveNumber = 1.e-5;
    constexpr double drag = viscositySum * waveNumber;
    const double stretching = (std::cosh(depth) - 1.) / (std::sinh(depth) + depth);
    const double bending = (std::cosh(depth) + 1.) / (std::sinh(depth) - depth);
    const auto mode = layeredMode(depth);
    for (double seconds : {0., std::numeric_limits<double>::denorm_min(), 1.e6, 1.e12, 1.e16}) {
        const auto response =
            slipResponse(mode, viscositySum, 0.02, waveNumber, 100., surfaceWeight, surfaceWeight, seconds).value();
        const auto mean = [seconds](double mobility) {
            const double exponent = seconds * (mobility * surfaceWeight / drag);
            return exponent == 0. ? mobility / drag : -std::expm1(-exponent) / seconds / surfaceWeight;
        };
        const auto inputs = std::format("Free film, kD=1, {} s", seconds);
        compare(failures, inputs + ", stretching", response.upperMetersPerPascalSecond, mean(stretching));
        compare(failures, inputs + ", symmetry", response.basalMetersPerPascalSecond, mean(stretching));
        compare(failures, inputs + ", bending",
                response.upperMetersPerPascalSecond + 2. * response.commonMetersPerPascalSecond, mean(bending));
        if (seconds <= 1.e6) {
            const auto wall =
                layeredResponse(mode, viscositySum, 0.02, waveNumber, 100., surfaceWeight, surfaceWeight, seconds)
                    .value();
            compare(failures, inputs + ", two uncapped walls", response.commonMetersPerPascalSecond,
                    2. * wall.commonMetersPerPascalSecond);
        }
    }
    // A very viscous substrate blocks normal motion but still allows slip.
    const auto fixed =
        slipResponse(mode, viscositySum, 2.e51, waveNumber, 100., surfaceWeight, basalWeight, 0.).value();
    const double sine = std::sinh(depth);
    compare(failures, "Immobile base, free shear", fixed.upperMetersPerPascalSecond,
            sine * sine / (sine * std::cosh(depth) + depth) / drag);
}

void checkTimeLimits(int& failures) {
    constexpr double waveNumber = 1.e-5;
    constexpr double gravitySeconds = 100.;
    const auto mode = layeredMode(1.);
    // In melt the fastest mode must relax on the gravity time, even
    // when the viscous time is many orders of magnitude shorter.
    const auto liquid =
        slipResponse(mode, 0.02, 0.02, waveNumber, gravitySeconds, surfaceWeight, basalWeight, gravitySeconds).value();
    const double common = liquid.commonMetersPerPascalSecond;
    const double surface = surfaceWeight * (liquid.upperMetersPerPascalSecond + common);
    const double base = basalWeight * (liquid.basalMetersPerPascalSecond + common);
    const double spread = std::hypot(surface - base, 2. * std::sqrt(surfaceWeight * basalWeight) * common);
    requireSimulationNear(failures, "Melt after one gravity time", 0.5 * gravitySeconds * (surface + base + spread),
                          1. - std::exp(-1.), 32. * rounding, "1");

    // With no density contrast the slow mode has zero rate. At fixed
    // surface height a basal pressure still drives the base at det(F)/(Fhh d).
    const auto neutralBaseSpeed = [&](double seconds) {
        const auto response =
            slipResponse(mode, 2.e21, 2.e21, waveNumber, gravitySeconds, surfaceWeight, 0., seconds).value();
        const double coupling = response.commonMetersPerPascalSecond;
        const double thickness = response.upperMetersPerPascalSecond;
        constexpr double pressurePascals = 1.e6;
        return pressurePascals * (response.basalMetersPerPascalSecond + coupling * thickness / (thickness + coupling));
    };
    const double initialSpeed = neutralBaseSpeed(0.);
    requireSimulationNear(failures, "Neutral base, 1 MPa at fixed surface, 1e16 s", neutralBaseSpeed(1.e16),
                          initialSpeed, 32. * rounding * initialSpeed, "m/s");
}

void checkEvolution(int& failures) {
    constexpr double waveNumber = 42. / planetReferenceRadiusMeters;
    const auto mode = layeredMode(42. / 64.);
    for (double viscosity : {0.0102, 1.e21, 6.52e23}) {
        for (double seconds : {0.125, 400., 1.e11, 1.e15}) {
            const auto evolution = [&](double duration) {
                const auto response =
                    slipResponse(mode, 2. * viscosity, 0.0204, waveNumber, 1. / std::sqrt(9.82030 * waveNumber),
                                 surfaceWeight, basalWeight, duration)
                        .value();
                const double common = response.commonMetersPerPascalSecond;
                // Remaining displacement in sqrt(K) coordinates after releasing a load.
                return std::array{1. - duration * surfaceWeight * (response.upperMetersPerPascalSecond + common),
                                  1. - duration * basalWeight * (response.basalMetersPerPascalSecond + common),
                                  -duration * std::sqrt(surfaceWeight * basalWeight) * common};
            };
            const auto [surface, base, coupling] = evolution(seconds);
            const auto [halfSurface, halfBase, halfCoupling] = evolution(0.5 * seconds);
            const auto inputs = std::format("Slip {} over 0.0102 Pa s, {} s", viscosity, seconds);
            // Allow absolute roundoff on the unit displacement after cancellation.
            constexpr double tolerance = 32. * rounding;
            requireSimulationNear(failures, (inputs + ", split surface").c_str(), surface,
                                  halfSurface * halfSurface + halfCoupling * halfCoupling, tolerance, "1");
            requireSimulationNear(failures, (inputs + ", split base").c_str(), base,
                                  halfBase * halfBase + halfCoupling * halfCoupling, tolerance, "1");
            requireSimulationNear(failures, (inputs + ", split coupling").c_str(), coupling,
                                  halfCoupling * (halfSurface + halfBase), tolerance, "1");
            const double spread = std::hypot(surface - base, 2. * coupling);
            requireSimulationCondition(
                failures, surface + base - spread >= -tolerance && surface + base + spread <= 2. + tolerance,
                (inputs + ", both modes decay without reversing").c_str());
        }
    }
}

void checkRejection(int& failures) {
    const auto mode = layeredMode(1.);
    for (double invalid :
         {0., -1., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        const auto inputs = std::format("Slip invalid value {}", invalid);
        for (std::size_t index = 0; index < 7; ++index) {
            if (invalid == 0. && index >= 5) {
                continue;
            }
            std::array<double, 7> parameters{1., 1., 1., 1., 1., 1., 1.};
            parameters[index] = invalid;
            const auto [upper, basal, wave, gravity, surface, base, seconds] = parameters;
            requireSimulationCondition(failures,
                                       !slipResponse(mode, upper, basal, wave, gravity, surface, base, seconds),
                                       std::format("{} at parameter {}", inputs, index).c_str());
        }
        requireSimulationCondition(failures, !slipResponse(layeredMode(invalid), 1., 1., 1., 1., 1., 1., 1.),
                                   (inputs + " for kD").c_str());
    }
}

} // namespace

int runSlipResponseTests() {
    int failures{};
    checkBoundarySolutions(failures);
    checkFreeFilm(failures);
    checkTimeLimits(failures);
    checkEvolution(failures);
    checkRejection(failures);
    return failures;
}

} // namespace derivean::simulation::test
