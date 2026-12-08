#include "viscous-momentum-exchange/fn/AdvanceViscousMomentum.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::viscousMomentumExchange {

namespace {

[[nodiscard]] double reducedMassKilograms(ViscousMomentumFace face) noexcept {
    const double smallerMass = std::min(face.firstMassKilograms, face.secondMassKilograms);
    const double largerMass = std::max(face.firstMassKilograms, face.secondMassKilograms);
    return smallerMass / (1.0 + smallerMass / largerMass);
}

[[nodiscard]] bool isPositiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

} // namespace

std::optional<double> computeViscousMomentumRelaxationSeconds(ViscousMomentumFace face) noexcept {
    if (!isPositiveFinite(face.firstMassKilograms) || !isPositiveFinite(face.secondMassKilograms) ||
        !isPositiveFinite(face.areaSquareMeters) || !isPositiveFinite(face.centroidSeparationMeters) ||
        !std::isfinite(face.dynamicViscosityPascalSeconds) || face.dynamicViscosityPascalSeconds < 0.0) {
        return std::nullopt;
    }
    if (face.dynamicViscosityPascalSeconds == 0.0) {
        return std::numeric_limits<double>::infinity();
    }

    const double viscousCouplingKilogramsPerSecond =
        face.dynamicViscosityPascalSeconds * (face.areaSquareMeters / face.centroidSeparationMeters);
    const double relaxationSeconds = reducedMassKilograms(face) / viscousCouplingKilogramsPerSecond;
    if (!isPositiveFinite(relaxationSeconds)) {
        return std::nullopt;
    }
    return relaxationSeconds;
}

std::optional<ViscousMomentumState> advanceViscousMomentum(
    ViscousMomentumFace face, ViscousMomentumState state, double stepSeconds) noexcept {
    if (!std::isfinite(stepSeconds) || stepSeconds < 0.0 || !std::isfinite(state.firstMomentumKilogramMetersPerSecond) ||
        !std::isfinite(state.secondMomentumKilogramMetersPerSecond) || !std::isfinite(state.accumulatedHeatJoules) ||
        state.accumulatedHeatJoules < 0.0) {
        return std::nullopt;
    }
    const auto relaxationSeconds = computeViscousMomentumRelaxationSeconds(face);
    if (!relaxationSeconds) {
        return std::nullopt;
    }
    if (stepSeconds == 0.0 || std::isinf(*relaxationSeconds)) {
        return state;
    }

    const double relativeSpeedMetersPerSecond = state.firstMomentumKilogramMetersPerSecond / face.firstMassKilograms -
        state.secondMomentumKilogramMetersPerSecond / face.secondMassKilograms;
    // Integrate Newtonian traction in time. Newton's third law gives a single impulse with opposite signs.
    const double exchangedFraction = -std::expm1(-stepSeconds / *relaxationSeconds);
    const double impulseKilogramMetersPerSecond =
        reducedMassKilograms(face) * (relativeSpeedMetersPerSecond * exchangedFraction);
    // Relative speed is linear in accumulated impulse. Its mean over transferred impulse gives the heat directly.
    const double heatGeneratedJoules =
        (impulseKilogramMetersPerSecond * (1.0 - 0.5 * exchangedFraction)) * relativeSpeedMetersPerSecond;
    const ViscousMomentumState next{
        state.firstMomentumKilogramMetersPerSecond - impulseKilogramMetersPerSecond,
        state.secondMomentumKilogramMetersPerSecond + impulseKilogramMetersPerSecond,
        state.accumulatedHeatJoules + heatGeneratedJoules,
    };
    if (!std::isfinite(next.firstMomentumKilogramMetersPerSecond) ||
        !std::isfinite(next.secondMomentumKilogramMetersPerSecond) || !std::isfinite(next.accumulatedHeatJoules)) {
        return std::nullopt;
    }
    return next;
}

} // namespace derivean::simulation::viscousMomentumExchange
