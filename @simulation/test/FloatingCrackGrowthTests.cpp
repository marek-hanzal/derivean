#include "floating-crack-growth/fn/EvaluateFloatingCrackGrowth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using floatingCrackGrowth::evaluateFloatingCrackGrowth;
using floatingCrackGrowth::FloatingCrackSpecimen;
using Status = floatingCrackGrowth::FloatingCrackGrowthResult::Status;
constexpr floatingElasticStrip::FloatingElasticStripGeometry geometry{3.0, 8.0, 170.0e9, 0.25, 30'000.0};
constexpr double thicknessMeters = 0.008;
constexpr FloatingCrackSpecimen specimen{1, 0.3, 0.3e6};
constexpr std::array threeThicknesses{thicknessMeters, thicknessMeters, thicknessMeters};
constexpr std::array threePressures{-1500.0, 3000.0, -1500.0};

[[nodiscard]] bool matchesThreeCellFixedPressureWork() {
    const auto result = evaluateFloatingCrackGrowth(geometry, threeThicknesses, threePressures, specimen);
    if (!result || result->status != Status::AtFitLimit) return false;
    // Closed-form response of the single curvature eigenmode of the three-cell system.
    // These compliance scales are the analytic antiderivative of x*Y(x)^2 evaluated at 0.3 and 0.6.
    constexpr double initialScale = 0.9974265197841466;
    constexpr double finalScale = 0.9830931491749892;
    constexpr double modulus = 170.0e9 / (1.0 - 0.25 * 0.25);
    constexpr double rigidity = modulus * thicknessMeters * thicknessMeters * thicknessMeters / 12.0;
    constexpr double curvatureRatio = 6.0 * rigidity / (30'000.0 * 81.0);
    const double centerMotion = 0.1 * (1.0 / (1.0 + finalScale * curvatureRatio) - 1.0 / (1.0 + initialScale * curvatureRatio));
    const double expectedWaveWork = 1.5 * 3000.0 * 24.0 * centerMotion;
    const double expectedFractureWork = (0.3e6 * 0.3e6 / modulus) * (8.0 * 0.3 * thicknessMeters);
    return std::abs(result->initialStiffnessScale - initialScale) < 1.0e-12 &&
        std::abs(result->finalStiffnessScale - finalScale) < 1.0e-12 &&
        std::abs(result->finalDepthMeters - 0.6 * thicknessMeters) < 1.0e-12 &&
        std::abs(result->waveWorkJoules - expectedWaveWork) < 1.0e-9 &&
        std::abs(result->storedEnergyChangeJoules - 0.5 * expectedWaveWork) < 1.0e-9 &&
        std::abs(result->fractureWorkJoules - expectedFractureWork) < 1.0e-12 &&
        std::abs(result->excessReleaseJoules - (0.5 * expectedWaveWork - expectedFractureWork)) < 1.0e-9 &&
        std::abs(result->energyResidualJoules) < 1.0e-9;
}

[[nodiscard]] bool redistributesStress() {
    std::array<double, 7> thicknesses{};
    thicknesses.fill(thicknessMeters);
    constexpr auto centerFlaw = FloatingCrackSpecimen{3, 0.3, 0.3e6};
    constexpr std::array pressures{0.0, 0.0, -1500.0, 3000.0, -1500.0, 0.0, 0.0};
    const auto result = evaluateFloatingCrackGrowth(geometry, thicknesses, pressures, centerFlaw);
    if (!result || result->status != Status::AtFitLimit) return false;
    const auto& change = result->upperStressChangePascals;
    // The overlaps of two [1,-2,1] curvature stencils are -4 at distance one and +1 at distance two.
    // Larger negative curvature at the flaw therefore increases positive curvature in its immediate neighbors.
    return change.size() == 5 && change[2] < 0.0 && change[1] < 0.0 && change[3] < 0.0 &&
        change[0] > 0.0 && change[4] > 0.0 && std::abs(change[1] - change[3]) < 1.0e-6;
}

[[nodiscard]] bool leavesSubcriticalAndClosedFlawsUnchanged() {
    constexpr std::array reversedPressures{1500.0, -3000.0, 1500.0};
    const auto closed = evaluateFloatingCrackGrowth(geometry, threeThicknesses, reversedPressures, specimen);
    const auto unloaded = evaluateFloatingCrackGrowth(geometry, threeThicknesses, std::array<double, 3>{}, specimen);
    const auto tough = evaluateFloatingCrackGrowth(geometry, threeThicknesses, threePressures, {1, 0.3, 1.0e8});
    if (!tough) return false;
    const auto atThreshold = evaluateFloatingCrackGrowth(
        geometry, threeThicknesses, threePressures, {1, 0.3, tough->initialIntensityPascalRootMeters});
    return closed && unloaded && atThreshold && closed->status == Status::NoOpeningLoad &&
        unloaded->status == Status::NoOpeningLoad && tough->status == Status::BelowThreshold &&
        atThreshold->status == Status::IncrementLimited &&
        std::ranges::all_of(std::array{&*closed, &*unloaded, &*tough, &*atThreshold}, [](const auto* result) {
            return result->initialDepthMeters == result->finalDepthMeters && result->fractureWorkJoules == 0.0 &&
                result->excessReleaseJoules == 0.0 && result->waveWorkJoules == 0.0 && result->upperStressChangePascals[0] == 0.0;
        });
}

} // namespace

int runFloatingCrackGrowthTests() {
    const bool energy = matchesThreeCellFixedPressureWork();
    const bool transfer = redistributesStress();
    const bool noGrowth = leavesSubcriticalAndClosedFlawsUnchanged();
    std::printf("[floating crack growth] fixed-pressure work=%d, stress redistribution=%d, no growth controls=%d\n",
        energy, transfer, noGrowth);
    return !(energy && transfer && noGrowth);
}

} // namespace derivean::simulation::test
