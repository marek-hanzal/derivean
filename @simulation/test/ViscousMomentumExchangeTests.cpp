#include "shear-bond-fracture/fn/EvaluateShearBondLoading.hpp"
#include "viscous-momentum-exchange/fn/AdvanceViscousMomentum.hpp"
#include "viscous-shear-travel/fn/EvaluateViscousShearTravel.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runViscousMomentumExchangeTests() {
    using namespace viscousMomentumExchange;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Viscous momentum exchange: %s\n", message);
        }
    };
    const auto near = [](double actual, double expected) { return std::abs(actual - expected) < 1e-13; };
    // Two unequal masses, 3 kg/s traction per unit of relative speed, and a 0.5 s relaxation time.
    constexpr ViscousMomentumFace face{2.0, 6.0, 0.5, 1.0, 6.0};
    constexpr ViscousMomentumState initial{8.0, -12.0, 3.0};
    const double halfRelativeSpeedSeconds = 0.5 * std::numbers::ln2;
    const auto halfway = advanceViscousMomentum(face, initial, halfRelativeSpeedSeconds);
    check(computeViscousMomentumRelaxationSeconds(face) == 0.5 && halfway &&
        near(halfway->firstMomentumKilogramMetersPerSecond, 3.5) &&
        near(halfway->secondMomentumKilogramMetersPerSecond, -7.5),
        "a known half-life transfers one signed impulse between unequal masses");

    if (halfway) {
        const double first = halfway->firstMomentumKilogramMetersPerSecond;
        const double second = halfway->secondMomentumKilogramMetersPerSecond;
        const double kineticEnergy = first * first / 4.0 + second * second / 12.0;
        check(near(first + second, -4.0) && near(halfway->accumulatedHeatJoules, 23.25) &&
            near(kineticEnergy + halfway->accumulatedHeatJoules, 31.0),
            "equal and opposite impulse preserves total momentum; kinetic energy loss becomes heat");
        const auto repeated = advanceViscousMomentum(face, *halfway, halfRelativeSpeedSeconds);
        const auto combined = advanceViscousMomentum(face, initial, 2.0 * halfRelativeSpeedSeconds);
        check(repeated && combined &&
            near(repeated->firstMomentumKilogramMetersPerSecond, combined->firstMomentumKilogramMetersPerSecond) &&
            near(repeated->secondMomentumKilogramMetersPerSecond, combined->secondMomentumKilogramMetersPerSecond) &&
            near(repeated->accumulatedHeatJoules, combined->accumulatedHeatJoules),
            "two half-life steps agree with one combined step including heat");
    }

    const auto reversed = advanceViscousMomentum(face, {-8.0, 12.0, 3.0}, halfRelativeSpeedSeconds);
    const auto terminal = advanceViscousMomentum(face, initial, 1000.0);
    check(reversed && near(reversed->firstMomentumKilogramMetersPerSecond, -3.5) &&
        near(reversed->secondMomentumKilogramMetersPerSecond, 7.5) && near(reversed->accumulatedHeatJoules, 23.25) &&
        terminal && near(terminal->firstMomentumKilogramMetersPerSecond / 2.0, -0.5) &&
        near(terminal->secondMomentumKilogramMetersPerSecond / 6.0, -0.5) &&
        near(terminal->accumulatedHeatJoules, 30.0),
        "reversing both directions reverses impulse and the long step relaxes without overshoot");

    const auto equal = advanceViscousMomentum(face, {4.0, 12.0, 3.0}, 1.0);
    const auto unchanged = advanceViscousMomentum(face, initial, 0.0);
    auto inviscidFace = face;
    inviscidFace.dynamicViscosityPascalSeconds = 0.0;
    const auto inviscid = advanceViscousMomentum(inviscidFace, initial, 1.0);
    check(equal && equal->firstMomentumKilogramMetersPerSecond == 4.0 &&
        equal->secondMomentumKilogramMetersPerSecond == 12.0 && equal->accumulatedHeatJoules == 3.0 &&
        unchanged && unchanged->firstMomentumKilogramMetersPerSecond == 8.0 &&
        inviscid && inviscid->secondMomentumKilogramMetersPerSecond == -12.0 && inviscid->accumulatedHeatJoules == 3.0,
        "equal velocity, zero time and zero viscosity exchange no impulse or heat");

    auto emptyFace = face;
    emptyFace.firstMassKilograms = 0.0;
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    check(!advanceViscousMomentum(emptyFace, initial, 1.0) && !advanceViscousMomentum(face, initial, -1.0) &&
        !advanceViscousMomentum(face, initial, invalid) &&
        !advanceViscousMomentum(face, {invalid, -12.0, 3.0}, 1.0),
        "absent matter and invalid state or time are rejected");

    using viscousShearTravel::evaluateViscousShearTravel;
    constexpr ViscousMomentumFace travelFace{2.0, 2.0, 1.0, 1.0, 1.0};
    constexpr ViscousMomentumState travelInitial{2.0, 0.0, 0.0};
    const auto travel = evaluateViscousShearTravel(travelFace, travelInitial, 1.0);
    const double expectedSecondTravel = 0.5 * std::exp(-1.0);
    check(travel && near(travel->secondDisplacementMeters, expectedSecondTravel) &&
        near(travel->firstDisplacementMeters, 1.0 - expectedSecondTravel),
        "integrating the exponential velocity over one relaxation time gives the signed travel of both masses");
    const auto ballistic = evaluateViscousShearTravel(inviscidFace, initial, 1.0);
    check(ballistic && near(ballistic->firstDisplacementMeters, 4.0) && near(ballistic->secondDisplacementMeters, -2.0),
        "both bodies keep their initial velocity without viscosity");
    constexpr double shortSeconds = 1e-8;
    const auto shortTravel = evaluateViscousShearTravel(travelFace, travelInitial, shortSeconds);
    check(shortTravel && std::abs(shortTravel->secondDisplacementMeters / (0.25 * shortSeconds * shortSeconds) - 1.0) < 1e-8,
        "short steps preserve the quadratic displacement of the initially stationary mass");

    using shearBondFracture::evaluateShearBondLoading;
    // Stiffness is 4 N/m and the 2 m² face costs 2 J. One meter of shear reaches the threshold.
    const auto below = evaluateShearBondLoading(0.5, 2.0, 2.0, 4.0, 1.0);
    const auto threshold = evaluateShearBondLoading(1.0, 2.0, 2.0, 4.0, 1.0);
    const auto overloaded = evaluateShearBondLoading(-2.0, 2.0, 2.0, 4.0, 1.0);
    check(below && near(below->appliedWorkJoules, 0.5) && near(below->elasticEnergyJoules, 0.5) &&
        below->fractureWorkJoules == 0.0 && threshold && near(threshold->fractureWorkJoules, 2.0) &&
        overloaded && near(overloaded->fractureWorkJoules, 2.0) && overloaded->elasticEnergyJoules == 0.0 &&
        overloaded->appliedWorkJoules == overloaded->fractureWorkJoules &&
        !evaluateShearBondLoading(1.0, 2.0, 2.0, 4.0, 0.0),
        "shear stores recoverable work below threshold and stops supplying work at failure in either direction");
    return failures;
}

} // namespace derivean::simulation::test
