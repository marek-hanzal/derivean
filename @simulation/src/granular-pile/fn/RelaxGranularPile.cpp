#include "granular-pile/fn/RelaxGranularPile.hpp"

#include "granular-pile/fn/MeasureGranularPile.hpp"
#include "granular-slope/fn/ComputeGranularMassPerHeight.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::granularPile {

namespace {

[[nodiscard]] bool isNonnegativeFinite(double value) noexcept {
    return std::isfinite(value) && value >= 0.0;
}

[[nodiscard]] double computeSignedTransfer(double outwardMassDifference, double oppositeOutwardMassDifference,
    double stopMassDifference, bool unstable, bool oppositeUnstable) noexcept {
    if (!unstable) {
        return 0.0;
    }
    const double excessMass = std::max(0.0, std::abs(outwardMassDifference) - stopMassDifference);
    const double isolatedTransfer = 0.5 * excessMass;
    if (!oppositeUnstable) {
        return std::copysign(isolatedTransfer, outwardMassDifference);
    }

    // Both transfers alter the center, so twice this transfer and a signed contribution
    // from the opposite transfer remove the excess at this face.
    const double oppositeExcessMass = std::max(0.0, std::abs(oppositeOutwardMassDifference) - stopMassDifference);
    const bool transfersOppose = std::signbit(outwardMassDifference) == std::signbit(oppositeOutwardMassDifference);
    const double coupledTransfer = transfersOppose
        ? std::clamp((2.0 / 3.0) * (excessMass - 0.5 * oppositeExcessMass), 0.0, isolatedTransfer)
        : (2.0 / 3.0) * excessMass + (1.0 / 3.0) * oppositeExcessMass;
    return std::copysign(coupledTransfer, outwardMassDifference);
}

[[nodiscard]] double computeFrictionWork(double transferredMass, double gravity,
    double initialDrop, double finalDrop) noexcept {
    if (transferredMass == 0.0) {
        return 0.0;
    }
    // The head falls linearly when both transfers progress together.
    return transferredMass * (gravity * (0.5 * initialDrop + 0.5 * finalDrop));
}

} // namespace

std::optional<GranularPileReadings> measureGranularPile(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    GranularPileState state) noexcept {
    const auto massPerHeight = granularSlope::computeGranularMassPerHeight(geometry, material);
    if (!massPerHeight || !isNonnegativeFinite(state.leftMassKilograms) || !isNonnegativeFinite(state.centerMassKilograms) ||
        !isNonnegativeFinite(state.rightMassKilograms) || !isNonnegativeFinite(state.dissipatedEnergyJoules)) {
        return std::nullopt;
    }
    const double leftHeight = state.leftMassKilograms / *massPerHeight;
    const double centerHeight = state.centerMassKilograms / *massPerHeight;
    const double rightHeight = state.rightMassKilograms / *massPerHeight;
    const double totalMass = state.centerMassKilograms + (state.leftMassKilograms + state.rightMassKilograms);
    const double shoulderMassMoments =
        state.leftMassKilograms * (0.5 * leftHeight) + state.rightMassKilograms * (0.5 * rightHeight);
    const double energy = geometry.gravityMetersPerSecondSquared *
        (state.centerMassKilograms * (0.5 * centerHeight) + shoulderMassMoments);
    if (!std::isfinite(totalMass) || !std::isfinite(energy)) {
        return std::nullopt;
    }
    return GranularPileReadings{leftHeight, centerHeight, rightHeight,
        std::atan2((state.centerMassKilograms - state.leftMassKilograms) / *massPerHeight, geometry.centerSpacingMeters),
        std::atan2((state.centerMassKilograms - state.rightMassKilograms) / *massPerHeight, geometry.centerSpacingMeters),
        totalMass, energy};
}

std::optional<GranularPileState> relaxGranularPile(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    GranularPileState state) noexcept {
    const auto initial = measureGranularPile(geometry, material, state);
    if (!initial) {
        return std::nullopt;
    }
    const bool leftUnstable = std::abs(initial->leftOutwardSlopeRadians) > material.startAngleRadians;
    const bool rightUnstable = std::abs(initial->rightOutwardSlopeRadians) > material.startAngleRadians;
    if (geometry.gravityMetersPerSecondSquared == 0.0 || (!leftUnstable && !rightUnstable)) {
        return state;
    }

    const double massPerHeight = geometry.cellAreaSquareMeters * material.bulkDensityKilogramsPerCubicMeter;
    const double stopHeight = geometry.centerSpacingMeters * std::tan(material.stopAngleRadians);
    const double stopMassDifference = stopHeight * massPerHeight;
    if (!std::isfinite(stopMassDifference)) {
        return std::nullopt;
    }
    const double leftDifference = state.centerMassKilograms - state.leftMassKilograms;
    const double rightDifference = state.centerMassKilograms - state.rightMassKilograms;
    const double leftTransfer = computeSignedTransfer(
        leftDifference, rightDifference, stopMassDifference, leftUnstable, rightUnstable);
    const double rightTransfer = computeSignedTransfer(
        rightDifference, leftDifference, stopMassDifference, rightUnstable, leftUnstable);
    // Apply the signed net transfer to the center once, after both faces have read the starting state.
    GranularPileState next{
        state.leftMassKilograms + leftTransfer, state.centerMassKilograms - (leftTransfer + rightTransfer),
        state.rightMassKilograms + rightTransfer, state.dissipatedEnergyJoules,
    };
    const double leftWork = computeFrictionWork(leftTransfer, geometry.gravityMetersPerSecondSquared,
        leftDifference / massPerHeight, (next.centerMassKilograms - next.leftMassKilograms) / massPerHeight);
    const double rightWork = computeFrictionWork(rightTransfer, geometry.gravityMetersPerSecondSquared,
        rightDifference / massPerHeight, (next.centerMassKilograms - next.rightMassKilograms) / massPerHeight);
    next.dissipatedEnergyJoules += leftWork + rightWork;
    if (!isNonnegativeFinite(next.centerMassKilograms) || !isNonnegativeFinite(next.leftMassKilograms) ||
        !isNonnegativeFinite(next.rightMassKilograms) || !isNonnegativeFinite(next.dissipatedEnergyJoules)) {
        return std::nullopt;
    }
    return next;
}

} // namespace derivean::simulation::granularPile
