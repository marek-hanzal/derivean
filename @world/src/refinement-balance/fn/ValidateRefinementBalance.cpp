#include "refinement-balance/fn/ValidateRefinementBalance.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "refinement-balance/schema/RefinementBalanceInput.hpp"
#include <algorithm>
#include <cstddef>
#include <expected>
#include <string>

namespace derivean::world {
namespace {
bool angularMomentumFits(const RefinementBalanceInput& child, const ExactMaterialFieldVector& angularMomentumOrigin,
                         const ExactMaterialFieldNumber& tolerance) {
    if (child.momentumDensityShift == ExactMaterialFieldVector{}) {
        return true;
    }
    ExactMaterialFieldVector center;
    ExactMaterialFieldVector maximumArm{};
    ExactMaterialFieldVector absoluteMeanMomentum{};
    for (std::size_t axis = 0; axis < center.size(); ++axis) {
        center[axis] = child.geometry.centroidMeters[axis] - angularMomentumOrigin[axis];
    }
    for (std::size_t corner = 0; corner < child.extent.cornersMeters.size(); ++corner) {
        const auto position = exactMaterialFieldPosition(child.extent.cornersMeters[corner]);
        for (std::size_t axis = 0; axis < center.size(); ++axis) {
            maximumArm[axis] =
                std::max(maximumArm[axis], ExactMaterialFieldNumber(abs(position[axis] - angularMomentumOrigin[axis])));
            absoluteMeanMomentum[axis] += abs(child.momentumDensity[corner][axis]) / 4;
        }
    }
    // Both sides use the same origin. The error density is constant, so its angular moment
    // uses only the first moment. The absolute scale bounds the two original cross terms separately.
    for (std::size_t axis = 0; axis < center.size(); ++axis) {
        const auto first = (axis + 1) % center.size();
        const auto second = (axis + 2) % center.size();
        const ExactMaterialFieldNumber error =
            center[first] * child.momentumDensityShift[second] - center[second] * child.momentumDensityShift[first];
        const ExactMaterialFieldNumber scale =
            maximumArm[first] * absoluteMeanMomentum[second] + maximumArm[second] * absoluteMeanMomentum[first];
        if (abs(error) > tolerance * scale) {
            return false;
        }
    }
    return true;
}

bool kineticEnergyFits(const RefinementBalanceInput& child, const ExactMaterialFieldNumber& densityRelativeError,
                       const ExactMaterialFieldNumber& tolerance) {
    if (child.momentumDensityShift == ExactMaterialFieldVector{}) {
        return densityRelativeError <= tolerance * (1 - densityRelativeError);
    }
    const auto maximumDensity = *std::ranges::max_element(child.density);
    ExactMaterialFieldNumber meanDensity = 0;
    ExactMaterialFieldVector maximumVelocityError{};
    ExactMaterialFieldVector momentumSum{};
    ExactMaterialFieldNumber squaredMomentumSum = 0;
    for (std::size_t corner = 0; corner < child.density.size(); ++corner) {
        const auto& density = child.density[corner];
        if (density == 0) {
            return false;
        }
        meanDensity += density / 4;
        for (std::size_t axis = 0; axis < momentumSum.size(); ++axis) {
            const auto& momentum = child.momentumDensity[corner][axis];
            momentumSum[axis] += momentum;
            squaredMomentumSum += momentum * momentum;
            maximumVelocityError[axis] = std::max(
                maximumVelocityError[axis], ExactMaterialFieldNumber(abs(child.momentumDensityShift[axis]) / density));
        }
    }
    ExactMaterialFieldNumber squaredVelocityError = 0;
    for (std::size_t axis = 0; axis < momentumSum.size(); ++axis) {
        squaredMomentumSum += momentumSum[axis] * momentumSum[axis];
        squaredVelocityError += maximumVelocityError[axis] * maximumVelocityError[axis];
    }
    if (squaredMomentumSum == 0) {
        return false;
    }
    // The affine squared momentum has barycentric weights 1/10 and 1/20 (Powell and Abel).
    // Dividing it by maximum density bounds the old energy below. Cauchy–Schwarz bounds the
    // mixed old/error term. Both use energy per volume, with the factor 1/2 cancelling in the ratio.
    const ExactMaterialFieldNumber errorRatio =
        meanDensity * squaredVelocityError * 20 * maximumDensity / squaredMomentumSum;
    const ExactMaterialFieldNumber remaining =
        tolerance * (1 - densityRelativeError) - densityRelativeError - errorRatio;
    return remaining >= 0 && 4 * errorRatio <= remaining * remaining;
}
} // namespace

std::expected<void, std::string> validateRefinementBalance(const RefinementBalanceInput& child,
                                                           const ExactMaterialFieldVector& angularMomentumOrigin,
                                                           const ExactMaterialFieldVector& ancestorCentroid,
                                                           const ExactMaterialFieldNumber& relativeTolerance) {
    ExactMaterialFieldNumber densityRelativeError = 0;
    for (const auto& density : child.density) {
        if (child.densityShift == 0) {
            break;
        }
        if (density <= 0) {
            return std::unexpected("refinement changed a zero-density gravity source");
        }
        densityRelativeError =
            std::max(densityRelativeError, ExactMaterialFieldNumber(abs(child.densityShift / density)));
    }
    // A pointwise bound on a nonnegative source also bounds the potential and the
    // self-interaction with the same Newtonian kernel; see material-refinement.md.
    if (densityRelativeError * (2 + densityRelativeError) > relativeTolerance) {
        return std::unexpected("refinement exceeds the gravity source budget");
    }
    if (!angularMomentumFits(child, angularMomentumOrigin, relativeTolerance) ||
        (angularMomentumOrigin != ancestorCentroid &&
         !angularMomentumFits(child, ancestorCentroid, relativeTolerance))) {
        return std::unexpected("refinement exceeds the angular momentum budget");
    }
    if (!kineticEnergyFits(child, densityRelativeError, relativeTolerance)) {
        return std::unexpected("refinement exceeds the resolved kinetic energy budget");
    }
    return {};
}
} // namespace derivean::world
