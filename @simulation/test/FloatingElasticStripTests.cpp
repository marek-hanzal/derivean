#include "floating-elastic-strip/fn/EvaluateFloatingElasticStrip.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numeric>

namespace derivean::simulation::test {
namespace {

using namespace floatingElasticStrip;
constexpr FloatingElasticStripGeometry geometry{3.0, 8.0, 170.0e9, 0.25, 30'000.0};

[[nodiscard]] double rigidityNewtonsMeters(double thicknessMeters) noexcept {
    return geometry.youngModulusPascals * std::pow(thicknessMeters, 3.0) /
        (12.0 * (1.0 - geometry.poissonRatio * geometry.poissonRatio));
}

[[nodiscard]] bool matchesThreeCellMode(double thicknessMeters) {
    constexpr std::array<double, 3> shape{-0.05, 0.10, -0.05};
    const std::array thicknesses{thicknessMeters, thicknessMeters, thicknessMeters};
    std::array<double, 3> pressures{};
    std::ranges::transform(shape, pressures.begin(),
        [](double displacement) { return geometry.hydrostaticStiffnessPascalsPerMeter * displacement; });
    const auto response = evaluateFloatingElasticStrip(geometry, thicknesses, pressures);
    // The curvature vector [-1, 2, -1] is an eigenvector of its own outer product with eigenvalue six.
    const double ratio = 6.0 * rigidityNewtonsMeters(thicknessMeters) /
        (geometry.hydrostaticStiffnessPascalsPerMeter * std::pow(geometry.cellLengthMeters, 4.0));
    if (!response || response->upperBendingStressPascals.size() != 1) return false;
    const double centerMeters = shape[1] / (1.0 + ratio);
    const double endMeters = shape[0] / (1.0 + ratio);
    const double expectedStress = 12.0 * rigidityNewtonsMeters(thicknessMeters) * (centerMeters - endMeters) /
        (thicknessMeters * thicknessMeters * geometry.cellLengthMeters * geometry.cellLengthMeters);
    std::ranges::transform(pressures, pressures.begin(), [](double pressure) { return -pressure; });
    const auto reversed = evaluateFloatingElasticStrip(geometry, thicknesses, pressures);
    return response->upperBendingStressPascals.front() > 0.0 &&
        std::abs(response->upperBendingStressPascals.front() / expectedStress - 1.0) < 1.0e-13 &&
        reversed && reversed->upperBendingStressPascals.front() == -response->upperBendingStressPascals.front() &&
        std::ranges::equal(response->deflectionsMeters, shape,
            [ratio](double actual, double unrestrained) { return std::abs(actual - unrestrained / (1.0 + ratio)) < 1.0e-14; });
}

[[nodiscard]] bool matchesVariableThicknessEquilibrium() {
    constexpr std::array thicknesses{0.027, 0.030, 0.050, 0.021, 0.045, 0.016};
    constexpr std::array deflections{0.062, 0.013, -0.029, -0.056, -0.010, 0.020};
    std::array<double, deflections.size()> loads{};
    std::ranges::transform(deflections, loads.begin(),
        [](double displacement) { return geometry.hydrostaticStiffnessPascalsPerMeter * displacement; });
    double expectedBendingEnergy = 0.0;
    std::array<double, deflections.size() - 2> expectedUpperStress{};
    for (std::size_t sample = 1; sample + 1 < deflections.size(); ++sample) {
        const double curvature = (deflections[sample - 1] - 2.0 * deflections[sample] + deflections[sample + 1]) /
            std::pow(geometry.cellLengthMeters, 2.0);
        const double moment = rigidityNewtonsMeters(thicknesses[sample]) * curvature;
        const double pressure = moment / std::pow(geometry.cellLengthMeters, 2.0);
        loads[sample - 1] += pressure;
        loads[sample] -= 2.0 * pressure;
        loads[sample + 1] += pressure;
        const double thickness = thicknesses[sample];
        expectedUpperStress[sample - 1] = -6.0 * moment / (thickness * thickness);
        expectedBendingEnergy += 0.5 * moment * curvature * geometry.widthMeters * geometry.cellLengthMeters;
    }
    const auto response = evaluateFloatingElasticStrip(geometry, thicknesses, loads);
    if (!response) return false;
    const auto released = evaluateFloatingElasticStrip(geometry, thicknesses, std::array<double, deflections.size()>{});
    const double elasticEnergy = response->bendingEnergyJoules + response->buoyancyEnergyJoules;
    const double meanDisplacementSum = std::accumulate(response->deflectionsMeters.begin(), response->deflectionsMeters.end(), 0.0);
    const double expectedDisplacementSum = std::accumulate(loads.begin(), loads.end(), 0.0) / geometry.hydrostaticStiffnessPascalsPerMeter;
    return released && released->bendingEnergyJoules == 0.0 &&
        std::ranges::all_of(released->deflectionsMeters, [](double displacement) { return displacement == 0.0; }) &&
        std::ranges::all_of(released->upperBendingStressPascals, [](double stress) { return stress == 0.0; }) &&
        std::ranges::equal(response->upperBendingStressPascals, expectedUpperStress,
            [](double actual, double expected) { return std::abs(actual - expected) < 1.0e-4; }) &&
        std::ranges::equal(response->deflectionsMeters, deflections,
            [](double actual, double expected) { return std::abs(actual - expected) < 1.0e-13; }) &&
        std::abs(response->bendingEnergyJoules - expectedBendingEnergy) < 1.0e-12 &&
        std::abs(response->appliedWorkJoules / elasticEnergy - 1.0) < 1.0e-13 &&
        std::abs(meanDisplacementSum - expectedDisplacementSum) < 1.0e-13;
}

[[nodiscard]] bool matchesFreeTranslationAndTilt() {
    constexpr std::array thicknesses{0.02, 0.03, 0.03, 0.02, 0.01};
    constexpr std::array affine{0.125, 0.250, 0.375, 0.500, 0.625};
    std::array<double, affine.size()> pressures{};
    std::ranges::transform(affine, pressures.begin(),
        [](double value) { return geometry.hydrostaticStiffnessPascalsPerMeter * value; });
    const auto response = evaluateFloatingElasticStrip(geometry, thicknesses, pressures);
    return response && response->bendingEnergyJoules < 1.0e-18 &&
        std::ranges::all_of(response->upperBendingStressPascals, [](double stress) { return std::abs(stress) < 1.0e-3; }) &&
        std::ranges::equal(response->deflectionsMeters, affine,
            [](double actual, double expected) { return std::abs(actual - expected) < 1.0e-14; });
}

} // namespace

int runFloatingElasticStripTests() {
    const bool threeCells = matchesThreeCellMode(0.02) && matchesThreeCellMode(0.04);
    const bool varyingThickness = matchesVariableThicknessEquilibrium();
    const bool freeEnds = matchesFreeTranslationAndTilt();
    const bool invalid = !evaluateFloatingElasticStrip(geometry, std::array{0.01, 0.0, 0.01}, std::array{1.0, 1.0, 1.0});
    std::printf("[floating elastic strip] analytic mode and stress sign=%d, varying thickness, stress and work=%d, free ends=%d, open strip rejected=%d\n",
        threeCells, varyingThickness, freeEnds, invalid);
    return !(threeCells && varyingThickness && freeEnds && invalid);
}

} // namespace derivean::simulation::test
