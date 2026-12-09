#include "floating-elastic-strip/fn/EvaluateFloatingElasticStrip.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::floatingElasticStrip {
namespace {

struct StripMatrixRow {
    double diagonal = 1.0;
    double firstLower = 0.0;
    double secondLower = 0.0;
};

[[nodiscard]] bool positiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

// Deposit the energy of one interior curvature sample using the stencil [1, -2, 1].
// With no curvature samples outside the strip, no moment or transverse force is prescribed at its ends.
void addCurvatureEnergy(std::span<StripMatrixRow, 3> rows, double weight) noexcept {
    rows[0].diagonal += weight;
    rows[1].diagonal += 4.0 * weight;
    rows[2].diagonal += weight;
    rows[1].firstLower -= 2.0 * weight;
    rows[2].firstLower -= 2.0 * weight;
    rows[2].secondLower += weight;
}

// Factor the positive definite band in place. Apply the two triangular solves to the load.
[[nodiscard]] bool solveStripEquilibrium(std::span<StripMatrixRow> rows, std::span<double> displacement) noexcept {
    for (std::size_t row = 0; row < rows.size(); ++row) {
        auto& current = rows[row];
        double eliminatedLoad = 0.0;
        if (row >= 2) {
            current.secondLower /= rows[row - 2].diagonal;
            current.firstLower -= current.secondLower * rows[row - 1].firstLower;
            eliminatedLoad += current.secondLower * displacement[row - 2];
        }
        if (row >= 1) {
            current.firstLower /= rows[row - 1].diagonal;
            eliminatedLoad += current.firstLower * displacement[row - 1];
        }
        const double pivot = current.diagonal - current.firstLower * current.firstLower - current.secondLower * current.secondLower;
        if (!positiveFinite(pivot)) return false;
        current.diagonal = std::sqrt(pivot);
        displacement[row] = (displacement[row] - eliminatedLoad) / current.diagonal;
    }
    for (std::size_t remaining = rows.size(); remaining > 0; --remaining) {
        const std::size_t row = remaining - 1;
        displacement[row] /= rows[row].diagonal;
        if (row >= 1) displacement[row - 1] -= rows[row].firstLower * displacement[row];
        if (row >= 2) displacement[row - 2] -= rows[row].secondLower * displacement[row];
    }
    return std::ranges::all_of(displacement, [](double value) { return std::isfinite(value); });
}

} // namespace

std::optional<FloatingElasticStripResponse> evaluateFloatingElasticStrip(const FloatingElasticStripGeometry& geometry,
    std::span<const double> thicknessesMeters, std::span<const double> appliedPressuresPascals,
    std::span<const double> bendingStiffnessScales, std::optional<std::size_t> openFaceIndex) {
    if (thicknessesMeters.size() < 3 || appliedPressuresPascals.size() != thicknessesMeters.size() ||
        (openFaceIndex && (*openFaceIndex == 0 || *openFaceIndex >= thicknessesMeters.size())) ||
        !positiveFinite(geometry.cellLengthMeters) || !positiveFinite(geometry.widthMeters) ||
        !positiveFinite(geometry.youngModulusPascals) || !positiveFinite(geometry.hydrostaticStiffnessPascalsPerMeter) ||
        !(geometry.poissonRatio > -1.0 && geometry.poissonRatio < 0.5) ||
        !std::ranges::all_of(thicknessesMeters, positiveFinite) ||
        !std::ranges::all_of(appliedPressuresPascals, [](double value) { return std::isfinite(value); }) ||
        (!bendingStiffnessScales.empty() && (bendingStiffnessScales.size() != thicknessesMeters.size() ||
            !std::ranges::all_of(bendingStiffnessScales, [](double scale) { return scale > 0.0 && scale <= 1.0; })))) {
        return std::nullopt;
    }

    const double cellLengthSquared = geometry.cellLengthMeters * geometry.cellLengthMeters;
    const double hydrostaticScale = geometry.hydrostaticStiffnessPascalsPerMeter;
    const double cylindricalModulus = geometry.youngModulusPascals / (1.0 - geometry.poissonRatio * geometry.poissonRatio);
    const double curvatureWeightFactor = (cylindricalModulus / 12.0) / (hydrostaticScale * cellLengthSquared * cellLengthSquared);
    const auto stiffnessScale = [&](std::size_t row) {
        // A curvature stencil crossing the open face can exert neither shear nor bending moment.
        if (openFaceIndex && (row == *openFaceIndex - 1 || row == *openFaceIndex)) return 0.0;
        return bendingStiffnessScales.empty() ? 1.0 : bendingStiffnessScales[row];
    };
    const auto curvatureWeight = [&](std::size_t row) {
        const double scale = stiffnessScale(row);
        if (scale == 0.0) return 0.0;
        const double thickness = thicknessesMeters[row];
        return (curvatureWeightFactor * thickness * thickness * thickness) * scale;
    };
    const std::size_t count = thicknessesMeters.size();
    std::vector<StripMatrixRow> rows(count);
    for (std::size_t sample = 1; sample + 1 < count; ++sample) {
        addCurvatureEnergy(std::span<StripMatrixRow, 3>{rows.data() + sample - 1, 3}, curvatureWeight(sample));
    }
    FloatingElasticStripResponse response{
        .deflectionsMeters = std::vector<double>(count),
        .upperBendingStressPascals = std::vector<double>(count - 2),
    };
    std::ranges::transform(appliedPressuresPascals, response.deflectionsMeters.begin(),
        [hydrostaticScale](double pressure) { return pressure / hydrostaticScale; });
    if (!solveStripEquilibrium(rows, response.deflectionsMeters)) return std::nullopt;

    const double halfCellArea = 0.5 * geometry.widthMeters * geometry.cellLengthMeters;
    const auto& displacement = response.deflectionsMeters;
    for (std::size_t cell = 0; cell < count; ++cell) {
        response.buoyancyEnergyJoules += halfCellArea * hydrostaticScale * displacement[cell] * displacement[cell];
        response.appliedWorkJoules += halfCellArea * appliedPressuresPascals[cell] * displacement[cell];
    }
    for (std::size_t sample = 1; sample + 1 < count; ++sample) {
        const double scale = stiffnessScale(sample);
        if (scale == 0.0) continue;
        const double secondDifference = (displacement[sample + 1] - displacement[sample]) -
            (displacement[sample] - displacement[sample - 1]);
        response.bendingEnergyJoules += halfCellArea * hydrostaticScale * curvatureWeight(sample) * secondDifference * secondDifference;
        // The upper fibre is compressed by positive (sagging) curvature in the upward-positive chart.
        const double curvaturePerMeter = secondDifference / cellLengthSquared;
        // With a compliance at this sample the stress is nominal, recovered from the moment on the gross section.
        const double stress = (-cylindricalModulus * (0.5 * thicknessesMeters[sample]) * curvaturePerMeter) * stiffnessScale(sample);
        if (!std::isfinite(stress)) return std::nullopt;
        response.upperBendingStressPascals[sample - 1] = stress;
    }
    if (!std::isfinite(response.bendingEnergyJoules) || !std::isfinite(response.buoyancyEnergyJoules) ||
        !std::isfinite(response.appliedWorkJoules)) return std::nullopt;
    return response;
}

} // namespace derivean::simulation::floatingElasticStrip
