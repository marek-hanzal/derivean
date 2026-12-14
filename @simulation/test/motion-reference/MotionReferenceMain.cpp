#include "motion-reference/Compare.hpp"
#include "motion-reference/ExactMotion.hpp"
#include "motion-reference/MotionLayers.hpp"
#include "motion-reference/SphereTrajectory.hpp"
#include <cstdio>
#include <exception>

namespace derivean::simulation::test::motionReference {
namespace {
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
    compare("analytic turning speed", turn.ratePerSecond * initialRadiusMeters, 0, 1e-10, "m/s");
}

void compareSphereRuns(double multiplier) {
    constexpr unsigned intervals = 28;
    constexpr double coarseLimitSeconds = 150;
    const SphereInventory inventory{0, 2, multiplier, {}};
    const auto original = followSphere(inventory, coarseLimitSeconds, intervals);
    checkSphere(original, inventory);
    const auto refined = followSphere(inventory, longestSubstepSeconds(original) / 2, intervals);
    checkSphere(refined, inventory);
    compareTrajectories(original, refined, false);
    auto translated = inventory;
    translated.velocityMetersPerSecond = {128, -96, 64};
    const auto moving = followSphere(translated, coarseLimitSeconds, intervals);
    checkSphere(moving, translated);
    compareTrajectories(original, moving, true);
}
} // namespace
} // namespace derivean::simulation::test::motionReference

int main() try {
    using namespace derivean::simulation::test::motionReference;
    checkMotionLayers();
    for (double multiplier : {1., 0.9, 1.1}) {
        checkExactSolution(multiplier);
        compareSphereRuns(multiplier);
    }
    // Vary the radial and angular partition independently at fixed time and pressure.
    for (const auto& inventory : {SphereInventory{0, 4, 1, {}}, SphereInventory{1, 2, 1, {}}}) {
        checkSphere(followSphere(inventory, 150, 1), inventory);
    }
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr, "Motion reference failed: %s\n", error.what());
    return 1;
}
