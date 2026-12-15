#include "motion-reference/Compare.hpp"
#include "motion-reference/ExactMotion.hpp"
#include "motion-reference/MotionLayers.hpp"
#include "motion-reference/SphereTrajectory.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <exception>
#include <limits>

namespace derivean::simulation::test::motionReference {
namespace {
void requireInvalidMotion(double multiplier, double seconds) {
    try {
        static_cast<void>(exactMotion(multiplier, seconds));
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("Analytical sphere accepted an invalid pressure multiplier or time");
}

void checkExactSolution(double multiplier) {
    const double halfPeriodSeconds = firstTurnSeconds(multiplier).value_or(*firstTurnSeconds(1.1));
    for (unsigned sample = 0; sample <= 128; ++sample) {
        const auto exact = exactMotion(multiplier, halfPeriodSeconds * sample / 64);
        const double invariant = exact.ratePerSecond * exact.ratePerSecond / frequencySquaredPerSecondSquared +
                                 multiplier / (exact.lengthFactor * exact.lengthFactor) - 2 / exact.lengthFactor;
        compare("analytic energy integral", invariant, multiplier - 2, 2e-14, "dimensionless");
    }
    const auto turn = exactMotion(multiplier, halfPeriodSeconds);
    compare("analytic turning scale", turn.lengthFactor, multiplier / (2 - multiplier), 2e-14, "dimensionless");
    compare("analytic turning speed", turn.ratePerSecond * initialRadiusMeters(), 0, 1e-10, "m/s");
}

void compareSphereRuns(double multiplier) {
    constexpr unsigned intervals = 28;
    std::array<double, intervals> limitsSeconds{};
    limitsSeconds.fill(intervalSeconds);
    const SphereInventory inventory{0, 2, multiplier, {}};
    const auto original = followSphere(inventory, limitsSeconds);
    checkSphere(original, inventory);
    // Each report covers the interval ending at this observation. Sample zero is the initial state.
    std::array<double, intervals> refinedLimitsSeconds{};
    for (std::size_t interval = 0; interval < intervals; ++interval) {
        const auto& accepted = original.at(interval + 1).state.report;
        refinedLimitsSeconds[interval] = std::min(30.0, 0.5 * accepted.shortestSubstepSeconds);
    }
    const auto refined = followSphere(inventory, refinedLimitsSeconds);
    checkSphere(refined, inventory);
    compareTrajectories(original, refined, false);
    compareSphereMeshes(multiplier);
    auto translated = inventory;
    translated.velocityMetersPerSecond = {128, -96, 64};
    const auto moving = followSphere(translated, limitsSeconds);
    checkSphere(moving, translated);
    compareTrajectories(original, moving, true);
}
} // namespace
} // namespace derivean::simulation::test::motionReference

int main() try {
    using namespace derivean::simulation::test::motionReference;
    checkMotionLayers();
    for (double multiplier : {0., -0.1, 2., 2.1, std::numeric_limits<double>::quiet_NaN()}) {
        requireInvalidMotion(multiplier, 10);
    }
    for (double seconds : {-1., std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        requireInvalidMotion(1, seconds);
        requireInvalidMotion(0.9, seconds);
    }
    for (double multiplier : {0.9, 1.1}) {
        const double periodSeconds = 2 * *firstTurnSeconds(multiplier);
        requireInvalidMotion(multiplier, std::nextafter(periodSeconds, std::numeric_limits<double>::infinity()));
    }
    for (double multiplier : {1., 0.9, 1.1}) {
        checkExactSolution(multiplier);
        compareSphereRuns(multiplier);
    }
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr, "Motion reference failed: %s\n", error.what());
    return 1;
}
