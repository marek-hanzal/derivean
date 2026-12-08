#include "granular-slope/fn/RelaxGranularSlope.hpp"
#include "granular-slope/fn/MeasureGranularSlope.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::granularSlope {

namespace {

struct ColumnProfile {
    double massPerMeterKilograms;
    double leftHeightMeters;
    double rightHeightMeters;
    double heightDifferenceMeters;
    double slopeRadians;
};

[[nodiscard]] bool isNonnegativeFinite(double value) noexcept {
    return std::isfinite(value) && value >= 0.0;
}

[[nodiscard]] std::optional<ColumnProfile> measureColumnProfile(
    GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material, GranularSlopeState state) noexcept {
    if (!isNonnegativeFinite(geometry.cellAreaSquareMeters) || geometry.cellAreaSquareMeters == 0.0 ||
        !isNonnegativeFinite(geometry.centerSpacingMeters) || geometry.centerSpacingMeters == 0.0 ||
        !isNonnegativeFinite(geometry.gravityMetersPerSecondSquared) ||
        !isNonnegativeFinite(material.bulkDensityKilogramsPerCubicMeter) || material.bulkDensityKilogramsPerCubicMeter == 0.0 ||
        !(0.0 <= material.stopAngleRadians && material.stopAngleRadians < material.startAngleRadians &&
            material.startAngleRadians < std::numbers::pi / 2.0) ||
        !isNonnegativeFinite(state.leftMassKilograms) || !isNonnegativeFinite(state.rightMassKilograms) ||
        !isNonnegativeFinite(state.dissipatedEnergyJoules)) {
        return std::nullopt;
    }
    const double massPerMeter = geometry.cellAreaSquareMeters * material.bulkDensityKilogramsPerCubicMeter;
    if (!isNonnegativeFinite(massPerMeter) || massPerMeter == 0.0) {
        return std::nullopt;
    }
    const double leftHeight = state.leftMassKilograms / massPerMeter;
    const double rightHeight = state.rightMassKilograms / massPerMeter;
    const double heightDifference = (state.leftMassKilograms - state.rightMassKilograms) / massPerMeter;
    if (!std::isfinite(leftHeight) || !std::isfinite(rightHeight)) {
        return std::nullopt;
    }
    return ColumnProfile{massPerMeter, leftHeight, rightHeight, heightDifference,
        std::atan2(heightDifference, geometry.centerSpacingMeters)};
}

} // namespace

std::optional<GranularSlopeState> relaxGranularSlope(
    GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material, GranularSlopeState state) noexcept {
    const auto profile = measureColumnProfile(geometry, material, state);
    if (!profile) {
        return std::nullopt;
    }
    if (geometry.gravityMetersPerSecondSquared == 0.0 || std::abs(profile->slopeRadians) <= material.startAngleRadians) {
        return state;
    }

    // The pair settles at the measured stopping grade. Each transfer lowers the donor and raises the receiver.
    const double initialRiseMeters = std::abs(profile->heightDifferenceMeters);
    const double finalRiseMeters = geometry.centerSpacingMeters * std::tan(material.stopAngleRadians);
    const double transferredMass = (0.5 * (initialRiseMeters - finalRiseMeters)) * profile->massPerMeterKilograms;
    const double leftToRightMass = std::copysign(transferredMass, profile->heightDifferenceMeters);
    // The driving head falls linearly with transferred mass, so its integrated gravity work uses the mean head.
    const double meanDropMeters = 0.5 * initialRiseMeters + 0.5 * finalRiseMeters;
    const double frictionWork = transferredMass * (geometry.gravityMetersPerSecondSquared * meanDropMeters);
    const GranularSlopeState next{
        state.leftMassKilograms - leftToRightMass,
        state.rightMassKilograms + leftToRightMass,
        state.dissipatedEnergyJoules + frictionWork,
    };
    if (!isNonnegativeFinite(transferredMass) || !isNonnegativeFinite(next.leftMassKilograms) ||
        !isNonnegativeFinite(next.rightMassKilograms) || !isNonnegativeFinite(next.dissipatedEnergyJoules)) {
        return std::nullopt;
    }
    return next;
}

std::optional<GranularSlopeReadings> measureGranularSlope(
    GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material, GranularSlopeState state) noexcept {
    const auto profile = measureColumnProfile(geometry, material, state);
    if (!profile) {
        return std::nullopt;
    }
    const double totalMass = state.leftMassKilograms + state.rightMassKilograms;
    const double energy = geometry.gravityMetersPerSecondSquared *
        (state.leftMassKilograms * (0.5 * profile->leftHeightMeters) + state.rightMassKilograms * (0.5 * profile->rightHeightMeters));
    if (!std::isfinite(totalMass) || !std::isfinite(energy)) {
        return std::nullopt;
    }
    return GranularSlopeReadings{profile->leftHeightMeters, profile->rightHeightMeters, profile->slopeRadians, totalMass, energy};
}

} // namespace derivean::simulation::granularSlope
