#include "SimulationTestSupport.hpp"
#include "lava-spreading/fn/LavaVelocity.hpp"

#include <cmath>
#include <format>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

using planet::lavaVelocityMetersPerSecond;

// Binary64 roundoff in the constructed head, products, square root and division.
constexpr double relativeTolerance = 16. * std::numeric_limits<double>::epsilon();

void checkProfiles(int& failures, bool covered) {
    constexpr double density = 2400.;
    constexpr double viscosity = 50.;
    constexpr double gravity = 10.;
    constexpr double distance = 64.;
    constexpr double gradient = 600.; // Pa/m driving shear alone
    for (double depth : {1.e-6, 0.05, 0.5, 1., 2.}) {
        // Integrate μ u'' = -gradient with a stationary bed and either a stationary
        // roof or zero surface shear. Simpson quadrature is exact for both parabolas.
        const auto profile = [&](double height) {
            const double otherRoot = covered ? depth : 2. * depth;
            return gradient * height * (otherRoot - height) / (2. * viscosity);
        };
        const double mean = (profile(0.) + 4. * profile(depth / 2.) + profile(depth)) / 6.;
        const double head = (gradient * distance / density + mean * mean / 2.) / gravity;
        const auto speed = lavaVelocityMetersPerSecond(depth, distance, head, gravity, density, viscosity, covered);
        const auto inputs = std::format("Depth {} m, length 64 m, head {} m, 10 m/s², 2400 kg/m³, 50 Pa s, covered {}",
                                        depth, head, covered);
        requireSimulationNear(failures, inputs.c_str(), speed.value_or(NAN), mean, relativeTolerance * mean, "m/s");
    }
}

void checkLimits(int& failures, bool covered) {
    // At 1 J/kg available and h <= 0.1 mm, kinetic loss is at most 5e-17 J/kg.
    // The volume flux per unit width therefore follows the viscous h³ law.
    for (double depth : {1.e-8, 5.e-5, 1.e-4}) {
        const auto speed = lavaVelocityMetersPerSecond(depth, 16., 0.1, 10., 2400., 50., covered);
        const double flux = (covered ? 0.25 : 1.) * depth * depth * depth;
        const auto inputs = std::format("Depth {} m, length 16 m, head 0.1 m, 10 m/s², 2400 kg/m³, 50 Pa s, covered {}",
                                        depth, covered);
        requireSimulationNear(failures, inputs.c_str(), depth * speed.value_or(NAN), flux, relativeTolerance * flux,
                              "m²/s");
    }

    // At negligible viscosity even a roof cannot lower the speed by more than
    // B = 12 μ ℓ / (ρ h²) = 8e-18 m/s relative to free fall through 0.8 m.
    const auto fast = lavaVelocityMetersPerSecond(1., 16., 0.8, 10., 2400., 1.e-16, covered);
    const auto inputs =
        std::format("Depth 1 m, length 16 m, head 0.8 m, 10 m/s², 2400 kg/m³, 1e-16 Pa s, covered {}", covered);
    requireSimulationNear(failures, inputs.c_str(), fast.value_or(NAN), 4., relativeTolerance * 4., "m/s");
}

void checkReachLength(int& failures) {
    // Keep head/length fixed. Halving or doubling the reach doubles or halves the
    // assumed kinetic loss per metre. At 16 m each term consumes 2 J/kg.
    for (double scale : {0.5, 1., 2.}) {
        const auto speed = lavaVelocityMetersPerSecond(1., 16. * scale, 0.4 * scale, 10., 2400., 50., false);
        const double expected = std::sqrt(scale * scale + 8. * scale) - scale;
        const auto inputs = std::format("Open, depth 1 m, length {} m, head {} m, 10 m/s², 2400 kg/m³, 50 Pa s",
                                        16. * scale, 0.4 * scale);
        requireSimulationNear(failures, inputs.c_str(), speed.value_or(NAN), expected, relativeTolerance * expected,
                              "m/s");
    }
}

void checkRange(int& failures) {
    // Exact powers of two. Both loss terms remain comparable even when the
    // driving potential and squared depth cannot be represented directly.
    for (double scale : {0x1p-1000, 0x1p-94, 0x1p94, 0x1p1000}) {
        const auto speed = lavaVelocityMetersPerSecond(scale, scale, scale, 1.5 * scale, 3. / scale, scale, false);
        const auto inputs = std::format("Open, depth = length = head = {} m, {} m/s², {} kg/m³, {} Pa s", scale,
                                        1.5 * scale, 3. / scale, scale);
        requireSimulationNear(failures, inputs.c_str(), speed.value_or(NAN), scale, relativeTolerance * scale, "m/s");
    }

    // In each case one loss term falls below binary64 precision relative to the other.
    const auto thin = lavaVelocityMetersPerSecond(0x1p-600, 0x1p600, 0x1p600, 0x1p600, 3., 1., false);
    const auto deep = lavaVelocityMetersPerSecond(0x1p600, 0x1p-600, 0x1p-600, 0x1p-601, 3., 1., false);
    requireSimulationNear(failures, "Open, 2^-600 m, 2^600 m reach and head, 2^600 m/s², 3 kg/m³, 1 Pa s",
                          thin.value_or(NAN), 0x1p-600, relativeTolerance * 0x1p-600, "m/s");
    requireSimulationNear(failures, "Open, 2^600 m, 2^-600 m reach and head, 2^-601 m/s², 3 kg/m³, 1 Pa s",
                          deep.value_or(NAN), 0x1p-600, relativeTolerance * 0x1p-600, "m/s");

    constexpr double smallest = std::numeric_limits<double>::denorm_min();
    constexpr double largest = std::numeric_limits<double>::max();
    requireSimulationCondition(failures, lavaVelocityMetersPerSecond(1., 1., smallest, 1., 3., 1., false) == smallest,
                               "Least positive head with unit drag still produces a subnormal speed");
    requireSimulationCondition(failures, !lavaVelocityMetersPerSecond(0x1p-600, 1., 1., 1., 3., 1., false),
                               "Reject positive speed rounded to zero for 2^-600 m film with unit head");
    requireSimulationCondition(failures, !lavaVelocityMetersPerSecond(1., 1., largest, largest, 3., 1., false),
                               "Reject speed overflow for maximum finite head and gravity with unit drag");
}

void checkScalingBoundary(int& failures) {
    // At either end of the direct range set μ = h² / ℓ, ρ = 3 and g ΔH = 1.5.
    // The exact open-channel speed is 1 m/s on both paths through the solver.
    for (double scale : {0x1p-96, 0x1p96}) {
        for (double distance : {std::nextafter(scale, 0.), scale, std::nextafter(scale, 2. * scale)}) {
            const double viscosity = scale * scale / distance;
            const auto speed = lavaVelocityMetersPerSecond(scale, distance, 1., 1.5, 3., viscosity, false);
            const auto inputs = std::format("Open, depth {} m, length {} m, head 1 m, 1.5 m/s², 3 kg/m³, {} Pa s",
                                            scale, distance, viscosity);
            requireSimulationNear(failures, inputs.c_str(), speed.value_or(NAN), 1., relativeTolerance, "m/s");
        }
    }
}

void checkExperiments(int& failures) {
    // Dietterich et al. (2015), supplementary tables 2–3, unobstructed controls.
    // Table 3 gives thickness at the nominal barrier site and front advance rate.
    // Use measured thickness and hold back the front speed, which differs from the depth mean.
    // In order below, thickness errors (two standard deviations) are 0.2, 0.1 and 1 mm.
    // Front standard errors are 0.02, rounded 0.00 and 0.3 mm/s.
    const auto compare = [&](double depth, double distance, double slopeDegrees, double density, double viscosity,
                             double frontSpeed) {
        constexpr double gravity = 9.81;
        const double slope = std::sin(slopeDegrees * std::numbers::pi / 180.);
        const double head = distance * slope;
        const auto mean = lavaVelocityMetersPerSecond(depth, distance, head, gravity, density, viscosity, false);
        const double speed = mean.value_or(NAN);
        const auto inputs = std::format("Depth {} m, reach {} m, slope {}°, 9.81 m/s², {} kg/m³, {} Pa s, "
                                        "front {} m/s, mean {} m/s ({:+.2f}%), viscous limit",
                                        depth, distance, slopeDegrees, density, viscosity, frontSpeed, speed,
                                        100. * (speed / frontSpeed - 1.));
        // The relative shortfall from the Jeffreys speed is v²/(2g ΔH),
        // bounded from above by substituting the viscous limit for v.
        const double limit = density * gravity * slope * depth * depth / (3. * viscosity);
        const double maximumLoss = limit * limit / (2. * gravity * head);
        requireSimulationNear(failures, inputs.c_str(), speed, limit, limit * (maximumLoss + relativeTolerance), "m/s");
        return speed;
    };

    // Resolve the separation between the two syrup controls. Half the measured
    // gap tests discrimination without treating the front errors as mean-speed errors.
    constexpr double fasterFront = 0.00086;
    constexpr double slowerFront = 0.00050;
    constexpr double halfGap = (fasterFront - slowerFront) / 2.;
    const double faster = compare(0.0071, 0.25, 15., 1443., 78.1, fasterFront);
    const double slower = compare(0.0074, 0.25, 10., 1443., 83.7, slowerFront);
    requireSimulationNear(failures, "Syrup, 15°, 1 mL/s, compare mean with front", faster, fasterFront, halfGap, "m/s");
    requireSimulationNear(failures, "Syrup, 10°, 0.75 mL/s, compare mean with front", slower, slowerFront, halfGap,
                          "m/s");

    // Cooling basalt at 220 mL/s illustrates the limit of a uniform-viscosity layer.
    // Report the mismatch without calibrating the solver to this experiment.
    compare(0.021, 0.50, 13.25, 2700., 150., 0.0245);
}

void checkDomain(int& failures) {
    for (bool covered : {false, true}) {
        requireSimulationCondition(failures,
                                   lavaVelocityMetersPerSecond(1., 1., -1., 1., 1., 1., covered) == 0. &&
                                       lavaVelocityMetersPerSecond(1., 1., 0., 1., 1., 1., covered) == 0. &&
                                       lavaVelocityMetersPerSecond(0., 1., 1., 1., 1., 1., covered) == 0. &&
                                       lavaVelocityMetersPerSecond(1., 1., 1., 0., 1., 1., covered) == 0.,
                                   "No forward flow uphill, at level heads, without liquid or without gravity");
    }
    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (double invalid : {-infinity, infinity, std::numeric_limits<double>::quiet_NaN(), -1., 0.}) {
        const auto inputs =
            std::format("Reject {} outside the valid input domains before checking for no flow", invalid);
        requireSimulationCondition(failures,
                                   !lavaVelocityMetersPerSecond(0., invalid, 0., 1., 1., 1., false) &&
                                       !lavaVelocityMetersPerSecond(0., 1., 0., 1., invalid, 1., false) &&
                                       !lavaVelocityMetersPerSecond(0., 1., 0., 1., 1., invalid, false),
                                   inputs.c_str());
        if (invalid != 0.) {
            requireSimulationCondition(failures,
                                       !lavaVelocityMetersPerSecond(invalid, 1., 0., 1., 1., 1., true) &&
                                           !lavaVelocityMetersPerSecond(0., 1., 0., invalid, 1., 1., true),
                                       inputs.c_str());
        }
        if (!std::isfinite(invalid)) {
            requireSimulationCondition(failures, !lavaVelocityMetersPerSecond(0., 1., invalid, 1., 1., 1., true),
                                       inputs.c_str());
        }
    }
}

} // namespace

int runLavaVelocityTests() {
    int failures{};
    for (bool covered : {false, true}) {
        checkProfiles(failures, covered);
        checkLimits(failures, covered);
    }
    checkReachLength(failures);
    checkRange(failures);
    checkScalingBoundary(failures);
    checkExperiments(failures);
    checkDomain(failures);
    return failures;
}

} // namespace derivean::simulation::test
