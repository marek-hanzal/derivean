#include "SimulationTestSupport.hpp"
#include "magma-friction/fn/FissureVelocity.hpp"

#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::fissureVelocityMetersPerSecond;

// Allow the rounding of the independent pressure calculation and the inverse,
// including the products, square root and final division. This is purely a binary64 tolerance.
constexpr double relativeTolerance = 16. * std::numeric_limits<double>::epsilon();

void checkFrictionBalance(int& failures) {
    // Impose a mean speed. Reconstruct the gradient directly from the friction
    // factor in Wilson & Head (1981), equations 1–3, without solving a quadratic.
    constexpr double density = 2700.;
    constexpr double viscosity = 0.1;
    for (double halfWidthMeters : {5.e-7, 0.005, 0.5, 1.}) {
        for (double velocity : {1.e-11, 0.001, 1., 20.}) {
            const double reynoldsNumber = 2. * halfWidthMeters * velocity * density / viscosity;
            const double friction = 24. / reynoldsNumber + 0.01;
            const double gradient = friction * density * velocity * velocity / (4. * halfWidthMeters);
            const auto context = std::format("{} Pa/m, {} m full width, 2700 kg/m³, 0.1 Pa s, Reynolds number {}",
                                             gradient, 2. * halfWidthMeters, reynoldsNumber);
            const auto speed = fissureVelocityMetersPerSecond(gradient, 2. * halfWidthMeters, density, viscosity);
            requireSimulationNear(failures, context.c_str(), speed.value_or(NAN), velocity,
                                  relativeTolerance * velocity, "m/s");
        }
    }

    // At 1 m/s the viscous and inertial pressure losses are both 12 Pa/m.
    // Scaling all three mass-dependent inputs must preserve the same speed even
    // when the unscaled discriminant would overflow or underflow.
    for (double scale : {1.e-200, 1., 1.e200}) {
        const auto speed = fissureVelocityMetersPerSecond(24. * scale, 1., 2400. * scale, scale);
        const auto context = std::format("24 Pa/m, 1 m, 2400 kg/m³, 1 Pa s, mass scale {}", scale);
        requireSimulationNear(failures, context.c_str(), speed.value_or(NAN), 1., relativeTolerance, "m/s");
    }
}

void checkRange(int& failures) {
    // Exact binary scalings stress the inverse independently of physical calibration.
    // In both cases the discarded drag contributes less than one binary64 spacing.
    const auto large = fissureVelocityMetersPerSecond(0x1p990, 0x1p100, 200. * 0x1p990, 1.);
    requireSimulationNear(failures, "2^990 Pa/m, 2^100 m, 200 × 2^990 kg/m³, 1 Pa s", large.value_or(NAN), 0x1p50,
                          relativeTolerance * 0x1p50, "m/s");
    const auto small = fissureVelocityMetersPerSecond(12. * 0x1p-1000, 0x1p-100, 0x1p-1000, 0x1p-1000);
    requireSimulationNear(failures, "12 × 2^-1000 Pa/m, 2^-100 m, 2^-1000 kg/m³, 2^-1000 Pa s", small.value_or(NAN),
                          0x1p-200, relativeTolerance * 0x1p-200, "m/s");
    requireSimulationCondition(failures,
                               !fissureVelocityMetersPerSecond(1., 0x1p-600, 1., 1.) &&
                                   !fissureVelocityMetersPerSecond(0x1p1000, 0x1p100, 0x1p-1000, 1.),
                               "Reject unrepresentable positive speed on underflow and overflow");
}

void checkLimits(int& failures) {
    // Equation 13 gives G w² / (12 μ). At one micron the omitted inertial
    // fraction is below 6e-19 and direct subtraction in equation 12 loses the root.
    const auto narrow = fissureVelocityMetersPerSecond(2400., 1.e-6, 2700., 20.);
    requireSimulationNear(failures, "2400 Pa/m, 1 µm, 2700 kg/m³, 20 Pa s", narrow.value_or(NAN), 1.e-11,
                          relativeTolerance * 1.e-11, "m/s");

    // Equation 12 evaluated separately in 100-digit decimal arithmetic.
    const auto wide = fissureVelocityMetersPerSecond(2400., 2., 2700., 0.1);
    constexpr double expected = 18.83397170398452;
    constexpr auto context = "2400 Pa/m, 2 m, 2700 kg/m³, 0.1 Pa s";
    requireSimulationNear(failures, context, wide.value_or(NAN), expected, relativeTolerance * expected, "m/s");
    // Equation 14 gives sqrt(2 G w / (K ρ)). For quadratic plus linear drag
    // the shortfall is bounded by half the linear/quadratic coefficient ratio.
    const double turbulentLimit = std::sqrt(9600. / 27.);
    requireSimulationNear(failures, context, wide.value_or(NAN), turbulentLimit, 12. * 0.1 / (27. * 2.), "m/s");
}

void checkChannelMeasurements(int& failures) {
    // Schultz & Flack (2013), Table I and equations 1–2. Smooth water channel.
    // The pressure gradient per density is 2 uτ² / H. The viscous length is ν/uτ.
    // Unit density cancels out. Only the measured bulk speed is held out.
    constexpr double heightMeters = 0.025;
    const auto compare = [&](double frictionSpeed, double viscousLengthMeters, double measuredSpeed) {
        const double gradient = 2. * frictionSpeed * frictionSpeed / heightMeters;
        const double viscosity = viscousLengthMeters * frictionSpeed;
        const auto speed = fissureVelocityMetersPerSecond(gradient, heightMeters, 1., viscosity);
        // K enters only through Kρ. Vary that coefficient by a factor of two
        // either way to test sensitivity. This range describes a model assumption.
        const auto lower = fissureVelocityMetersPerSecond(gradient, heightMeters, 2., viscosity);
        const auto upper = fissureVelocityMetersPerSecond(gradient, heightMeters, 0.5, viscosity);
        const auto context =
            std::format("Water, H = 25 mm, friction speed {} m/s, viscous length {} m, measured {} m/s, "
                        "K = 0.02 / 0.01 / 0.005 gives {} / {} / {} m/s",
                        frictionSpeed, viscousLengthMeters, measuredSpeed, lower.value_or(NAN), speed.value_or(NAN),
                        upper.value_or(NAN));
        requireSimulationCondition(failures,
                                   lower && speed && upper && *lower < *speed && *speed < *upper &&
                                       *lower < measuredSpeed && measuredSpeed < *upper,
                                   context.c_str());
    };
    compare(0.075, 12.5e-6, 1.48);
    compare(0.145, 6.47e-6, 3.13);
    compare(0.300, 3.13e-6, 6.99);
    compare(0.440, 2.15e-6, 10.69);
}

void checkDomain(int& failures) {
    for (double gradient : {-1., 0.}) {
        requireSimulationCondition(failures, fissureVelocityMetersPerSecond(gradient, 1., 2400., 1.) == 0.,
                                   "Nonpositive net drive in an open slot gives zero ascent");
    }
    requireSimulationCondition(failures, fissureVelocityMetersPerSecond(2400., 0., 2700., 20.) == 0.,
                               "No ascent through a closed slot under positive drive");
    requireSimulationCondition(failures, !fissureVelocityMetersPerSecond(0., -1., 1., 1.),
                               "Reject negative width even when the drive vanishes");
    for (double invalid : {-1., 0.}) {
        requireSimulationCondition(failures,
                                   !fissureVelocityMetersPerSecond(0., 0., invalid, 1.) &&
                                       !fissureVelocityMetersPerSecond(0., 0., 1., invalid),
                                   "Reject nonpositive density or viscosity even when the slot is closed");
    }
    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (double invalid : {-infinity, infinity, std::numeric_limits<double>::quiet_NaN()}) {
        const auto context = std::format("Reject {} in any input before testing for closure", invalid);
        requireSimulationCondition(failures,
                                   !fissureVelocityMetersPerSecond(invalid, 0., 1., 1.) &&
                                       !fissureVelocityMetersPerSecond(0., invalid, 1., 1.) &&
                                       !fissureVelocityMetersPerSecond(0., 0., invalid, 1.) &&
                                       !fissureVelocityMetersPerSecond(0., 0., 1., invalid),
                                   context.c_str());
    }
}

} // namespace

int runFissureVelocityTests() {
    int failures{};
    checkFrictionBalance(failures);
    checkRange(failures);
    checkLimits(failures);
    checkChannelMeasurements(failures);
    checkDomain(failures);
    return failures;
}

} // namespace derivean::simulation::test
