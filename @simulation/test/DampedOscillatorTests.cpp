#include "damped-oscillator/fn/AdvanceDampedOscillator.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runDampedOscillatorTests() {
    using namespace dampedOscillator;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Damped oscillator: %s\n", message);
        }
    };
    const auto near = [](double actual, double expected) {
        return std::abs(actual - expected) < 1e-13;
    };

    constexpr double quarterCycle = std::numbers::pi / 1.6;
    const double underdampedDecay = std::exp(-0.6 * quarterCycle);
    const auto underdamped = advanceDampedOscillator({2.0, 0.0}, 1.0, 1.2, quarterCycle);
    check(underdamped && near(underdamped->displacement, 1.5 * underdampedDecay) &&
              near(underdamped->displacementRatePerSecond, -2.5 * underdampedDecay),
          "underdamping has the analytic phase and decay");

    constexpr double criticalDisplacement = 4.0 / std::numbers::e;
    constexpr double criticalRate = -2.0 / std::numbers::e;
    for (const double damping : {std::nextafter(2.0, 0.0), 2.0, std::nextafter(2.0, 3.0)}) {
        const auto critical = advanceDampedOscillator({2.0, 0.0}, 1.0, damping, 1.0);
        check(critical && near(critical->displacement, criticalDisplacement) &&
                  near(critical->displacementRatePerSecond, criticalRate),
              "both solutions approach the continuous critical limit");
    }

    // Characteristic roots -1 and -4 with zero initial speed.
    const double slow = std::exp(-1.0);
    const double fast = std::exp(-4.0);
    const auto overdamped = advanceDampedOscillator({1.0, 0.0}, 2.0, 5.0, 1.0);
    check(overdamped && near(overdamped->displacement, (4.0 * slow - fast) / 3.0) &&
              near(overdamped->displacementRatePerSecond, 4.0 * (fast - slow) / 3.0),
          "overdamping preserves the two distinct exponential rates");
    // With extreme overdamping the slow rate tends to natural frequency squared divided by damping.
    constexpr double largeTimeAndRate = std::numeric_limits<double>::max();
    const auto stiff = advanceDampedOscillator({1.0, 0.0}, 0.5, largeTimeAndRate, largeTimeAndRate);
    check(stiff && near(stiff->displacement, std::exp(-0.25)),
          "extreme overdamping retains the resolved slow mode after the fast mode decays");
    return failures;
}

} // namespace derivean::simulation::test
