#include "refinement-flux/fn/ProjectContactFlux.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "refinement-flux/constant/RefinementFluxTolerance.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/ContactFluxProjection.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
using world::ExactMaterialFieldNumber;
using world::ExactPosition;

RefinementFluxBasis refinementFluxBasis(const world::MaterialVolume& extent) {
    RefinementFluxBasis basis{world::exactMaterialFieldGeometry(extent), {}, {}, {}, {}};
    const auto anchor = world::exactMaterialFieldPosition(extent.cornersMeters.front());
    std::array<ExactPosition, 3> edges;
    for (std::size_t corner = 0; corner < extent.cornersMeters.size(); ++corner) {
        const auto position = world::exactMaterialFieldPosition(extent.cornersMeters[corner]);
        basis.cornerOffsets[corner] = world::faceDifference(position, basis.geometry.centroidMeters);
        if (corner > 0) {
            edges[corner - 1] = world::faceDifference(position, anchor);
        }
    }
    const auto normal = world::faceCrossProduct(edges[1], edges[2]);
    const auto determinant = world::faceDotProduct(edges[0], normal);
    for (std::size_t edge = 0; edge < edges.size(); ++edge) {
        const auto reciprocal =
            world::faceCrossProduct(edges[(edge + 1) % edges.size()], edges[(edge + 2) % edges.size()]);
        for (std::size_t axis = 0; axis < reciprocal.size(); ++axis) {
            basis.derivatives[edge + 1][axis] = reciprocal[axis] / determinant;
            basis.derivatives.front()[axis] -= basis.derivatives[edge + 1][axis];
        }
    }
    for (const auto& corner : basis.cornerOffsets) {
        for (std::size_t row = 0; row < corner.size(); ++row) {
            basis.maximumArm[row] = std::max(basis.maximumArm[row], ExactMaterialFieldNumber{abs(corner[row])});
            for (std::size_t column = 0; column < corner.size(); ++column) {
                basis.centeredVolumeMoments[row][column] += corner[row] * corner[column];
            }
        }
    }
    const ExactMaterialFieldNumber momentScale = basis.geometry.volumeCubicMeters / 20;
    for (auto& row : basis.centeredVolumeMoments) {
        for (auto& moment : row) {
            moment *= momentScale;
        }
    }
    return basis;
}

ContactFluxProjection projectContactPosition(const RefinementFluxBasis& basis, const ExactPosition& position) {
    const auto displacement = world::faceDifference(position, basis.geometry.centroidMeters);
    ExactPosition projection;
    // Invert the tetrahedral barycentric mass matrix, V (1 + delta_ij) / 20.
    // The projected density has corner values (20 lambda_i(position) - 4) / V.
    for (const auto& derivative : basis.derivatives) {
        const auto weight = world::faceDotProduct(derivative, displacement);
        for (std::size_t axis = 0; axis < projection.size(); ++axis) {
            projection[axis] += derivative[axis] * weight;
        }
    }
    for (auto& coordinate : projection) {
        coordinate *= 20 / basis.geometry.volumeCubicMeters;
    }
    return {displacement, projection};
}

void addAffineFlux(AffineFluxChange& change, const ExactMaterialFieldNumber& amount,
                   const ContactFluxProjection& projection) {
    if (amount == 0) {
        return;
    }
    change.amount += amount;
    change.absoluteContributions += abs(amount);
    for (std::size_t axis = 0; axis < projection.densityGradient.size(); ++axis) {
        change.gradient[axis] += projection.densityGradient[axis] * amount;
        change.firstMoment[axis] += projection.centeredPosition[axis] * amount;
    }
}

std::expected<void, std::string> applyAffineFlux(const RefinementFluxBasis& basis, const AffineFluxChange& change,
                                                 double& amount, world::Vector3Double& gradient) {
    if (change.absoluteContributions == 0) {
        return {};
    }
    const auto previousAmount = world::rationalCoordinate(amount);
    const auto previousGradient = world::exactMaterialFieldPosition(gradient);
    const ExactMaterialFieldNumber exactAmount = previousAmount + change.amount;
    ExactPosition exactGradient;
    for (std::size_t axis = 0; axis < exactGradient.size(); ++axis) {
        exactGradient[axis] = previousGradient[axis] + change.gradient[axis];
    }
    amount = world::roundRationalToBinary64(exactAmount);
    gradient = world::roundExactPosition(exactGradient);
    if (!std::isfinite(amount) || !world::finitePosition(gradient) || (amount == 0 && exactAmount != 0)) {
        return std::unexpected("unrepresentable affine flux result");
    }
    const ExactMaterialFieldNumber budget = change.absoluteContributions / relativeBalanceToleranceDenominator;
    if (abs(world::rationalCoordinate(amount) - exactAmount) > budget) {
        return std::unexpected("rounded affine flux integral exceeds local balance budget");
    }
    const auto gradientChange = world::faceDifference(world::exactMaterialFieldPosition(gradient), previousGradient);
    for (std::size_t axis = 0; axis < basis.centeredVolumeMoments.size(); ++axis) {
        const ExactMaterialFieldNumber residual =
            world::faceDotProduct(basis.centeredVolumeMoments[axis], gradientChange) - change.firstMoment[axis];
        if (abs(residual) > budget * basis.maximumArm[axis]) {
            return std::unexpected("rounded affine flux first moment exceeds local balance budget");
        }
    }
    return {};
}
} // namespace derivean::simulation::transfer::detail
