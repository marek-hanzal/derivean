#include "edge-crack-bending/fn/CriticalBendingCrackDepthMeters.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {
namespace {

using edgeCrackBending::criticalBendingCrackDepthMeters;
constexpr double surfaceTensionPascals = 10.0e6;
constexpr double thicknessMeters = 0.1;

[[nodiscard]] bool matchesIndependentBendingReference() noexcept {
    // Independent Tada fit, Gajdoš and Šperl (2020) equations 3–5. At a/h = 0.5
    // it gives 5.846827 MPa sqrt(m) for this thickness and load.
    constexpr double referenceToughness = 5.846827e6;
    constexpr double referenceDepthMeters = 0.05;
    const auto depth = criticalBendingCrackDepthMeters(surfaceTensionPascals, thicknessMeters, referenceToughness);
    // The two published geometry fits differ slightly. Allow 2% in the inverted depth.
    return depth && std::abs(*depth / referenceDepthMeters - 1.0) < 0.02;
}

[[nodiscard]] bool respectsLoadAndDepthRange() noexcept {
    constexpr double toughness = 3.0e6;
    const auto depth = criticalBendingCrackDepthMeters(surfaceTensionPascals, thicknessMeters, toughness);
    const auto stronger = criticalBendingCrackDepthMeters(surfaceTensionPascals, thicknessMeters, 2.0 * toughness);
    const auto greaterTension = criticalBendingCrackDepthMeters(2.0 * surfaceTensionPascals, thicknessMeters, toughness);
    // The independent fit places the a/h = 0.6 threshold near 8.24 MPa sqrt(m).
    const auto nearLimit = criticalBendingCrackDepthMeters(surfaceTensionPascals, thicknessMeters, 8.2e6);
    return depth && stronger && greaterTension && *greaterTension < *depth && *depth < *stronger &&
        nearLimit && *nearLimit > 0.059 && *nearLimit <= 0.06 &&
        !criticalBendingCrackDepthMeters(surfaceTensionPascals, thicknessMeters, 8.5e6);
}

[[nodiscard]] bool handlesNoOpeningOrInvalidInputs() noexcept {
    constexpr double toughness = 3.0e6;
    return !criticalBendingCrackDepthMeters(0.0, thicknessMeters, toughness) &&
        !criticalBendingCrackDepthMeters(-surfaceTensionPascals, thicknessMeters, toughness) &&
        !criticalBendingCrackDepthMeters(surfaceTensionPascals, 0.0, toughness) &&
        !criticalBendingCrackDepthMeters(surfaceTensionPascals, thicknessMeters, 0.0) &&
        !criticalBendingCrackDepthMeters(surfaceTensionPascals, thicknessMeters, std::numeric_limits<double>::quiet_NaN());
}

} // namespace

int runEdgeCrackBendingTests() {
    const bool reference = matchesIndependentBendingReference();
    const bool range = respectsLoadAndDepthRange();
    const bool unloaded = handlesNoOpeningOrInvalidInputs();
    std::printf("[edge crack bending] independent reference=%d, load and depth range=%d, no opening and invalid=%d\n",
        reference, range, unloaded);
    return !(reference && range && unloaded);
}

} // namespace derivean::simulation::test
