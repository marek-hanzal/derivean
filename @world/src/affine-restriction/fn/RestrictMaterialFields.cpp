#include "affine-restriction/fn/RestrictMaterialFields.hpp"
#include "affine-restriction/schema/RestrictedField.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-balance/fn/ValidateRefinementBalance.hpp"
#include "refinement-balance/schema/RefinementBalanceInput.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <span>
#include <string>
#include <utility>

namespace derivean::world {
namespace {
std::expected<RestrictedField, std::string> restrictField(const ExactMaterialFieldGeometry& parent,
                                                          const ExactMaterialFieldGeometry& child,
                                                          const std::array<ExactMaterialFieldVector, 4>& corners,
                                                          double integral, Vector3Double gradient, bool nonnegative,
                                                          const ExactMaterialFieldNumber& tolerance) {
    RestrictedField result{};
    ExactMaterialFieldNumber mean;
    ExactMaterialFieldNumber absoluteMean;
    if (gradient == Vector3Double{}) {
        mean = rationalCoordinate(integral) / parent.volumeCubicMeters;
        absoluteMean = abs(mean);
        result.sourceValues.fill(mean);
    } else {
        for (std::size_t corner = 0; corner < corners.size(); ++corner) {
            const auto value = exactMaterialFieldDensity(integral, gradient, parent, corners[corner]);
            mean += value / 4;
            absoluteMean += abs(value) / 4;
            result.sourceValues[corner] = value;
        }
    }
    const auto& volume = child.volumeCubicMeters;
    const ExactMaterialFieldNumber exactIntegral = mean * volume;
    result.integral = roundRationalToBinary64(exactIntegral);
    if (!std::isfinite(result.integral)) {
        return std::unexpected("refinement integral is not representable");
    }
    result.densityShift = (rationalCoordinate(result.integral) - exactIntegral) / volume;
    if (nonnegative && *std::ranges::min_element(result.sourceValues) + result.densityShift < 0) {
        // Use the upper adjacent value if rounding down would make an initially nonnegative trace negative.
        result.integral = std::nextafter(result.integral, std::numeric_limits<double>::infinity());
        if (!std::isfinite(result.integral)) {
            return std::unexpected("refinement component integral is not representable");
        }
        result.densityShift = (rationalCoordinate(result.integral) - exactIntegral) / volume;
    }
    // A shifted affine field differs by this constant everywhere, including at a clipped boundary.
    // The local budget also bounds the parent sum by the triangle inequality.
    if (abs(result.densityShift) > tolerance * absoluteMean) {
        return std::unexpected("refinement field error exceeds the local balance budget");
    }
    return result;
}

std::expected<MaterialPointInput, std::string> restrictChild(const MaterialFields& source, std::uint32_t owner,
                                                             const MaterialVolume& extent,
                                                             const ExactMaterialFieldGeometry& parent,
                                                             const ExactMaterialFieldGeometry& child,
                                                             const ExactMaterialFieldVector& angularMomentumOrigin,
                                                             const ExactMaterialFieldNumber& relativeTolerance) {
    std::array<ExactMaterialFieldVector, 4> corners;
    for (std::size_t corner = 0; corner < corners.size(); ++corner) {
        corners[corner] = exactMaterialFieldPosition(extent.cornersMeters[corner]);
    }
    RefinementBalanceInput balance{extent, child};
    const auto gradients = pointFieldGradients(source, owner);
    MaterialPointInput result{extent, {}, 0, {}, {gradients.begin(), gradients.end()}};
    const auto restrictQuantity = [&](double integral, MaterialFieldQuantity quantity, std::uint32_t component = 0) {
        return restrictField(parent, child, corners, integral, fieldGradient(gradients, quantity, component),
                             quantity == MaterialFieldQuantity::componentMass, relativeTolerance);
    };
    const auto parentComponents = pointComponents(source, owner);
    result.components.reserve(parentComponents.size());
    for (const auto& component : parentComponents) {
        const auto mass =
            restrictQuantity(component.kilograms, MaterialFieldQuantity::componentMass, component.component);
        if (!mass) {
            return std::unexpected("component " + std::to_string(component.component) + ": " + mass.error());
        }
        result.components.push_back({component.component, mass->integral});
        balance.densityShift += mass->densityShift;
        for (std::size_t corner = 0; corner < corners.size(); ++corner) {
            balance.density[corner] += mass->sourceValues[corner];
        }
    }
    const auto energy = restrictQuantity(source.internalEnergyJoules[owner], MaterialFieldQuantity::internalEnergy);
    if (!energy) {
        return std::unexpected("internal energy: " + energy.error());
    }
    result.internalEnergyJoules = energy->integral;

    constexpr std::array quantities{MaterialFieldQuantity::momentumX, MaterialFieldQuantity::momentumY,
                                    MaterialFieldQuantity::momentumZ};
    constexpr std::array axes{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};
    for (std::size_t axis = 0; axis < axes.size(); ++axis) {
        const auto momentum =
            restrictQuantity(source.momentumKilogramMetersPerSecond[owner].*axes[axis], quantities[axis]);
        if (!momentum) {
            return std::unexpected("momentum axis " + std::to_string(axis) + ": " + momentum.error());
        }
        result.momentumKilogramMetersPerSecond.*axes[axis] = momentum->integral;
        balance.momentumDensityShift[axis] = momentum->densityShift;
        for (std::size_t corner = 0; corner < corners.size(); ++corner) {
            balance.momentumDensity[corner][axis] = momentum->sourceValues[corner];
        }
    }
    if (auto validated =
            validateRefinementBalance(balance, angularMomentumOrigin, parent.centroidMeters, relativeTolerance);
        !validated) {
        return std::unexpected(validated.error());
    }
    return result;
}
} // namespace

std::expected<void, std::string> restrictMaterialFields(const MaterialFields& source, std::uint32_t owner,
                                                        std::span<const MaterialVolume> extents,
                                                        std::span<MaterialPointInput> output,
                                                        const ExactMaterialFieldVector& angularMomentumOrigin,
                                                        const ExactMaterialFieldNumber& relativeTolerance) {
    if (output.size() != extents.size()) {
        return std::unexpected("refinement requires one output slot for each child");
    }
    if (owner >= source.extents.size()) {
        return std::unexpected("refinement owner is outside the source inventory");
    }
    const auto parent = exactMaterialFieldGeometry(source.extents[owner]);
    ExactMaterialFieldNumber totalVolume = 0;
    for (std::size_t child = 0; child < extents.size(); ++child) {
        const auto geometry = exactMaterialFieldGeometry(extents[child]);
        if (geometry.volumeCubicMeters <= 0) {
            return std::unexpected("refinement child has zero exact volume");
        }
        totalVolume += geometry.volumeCubicMeters;
        auto restricted =
            restrictChild(source, owner, extents[child], parent, geometry, angularMomentumOrigin, relativeTolerance);
        if (!restricted) {
            return std::unexpected("child " + std::to_string(child) + ": " + restricted.error());
        }
        output[child] = std::move(*restricted);
    }
    if (totalVolume != parent.volumeCubicMeters) {
        return std::unexpected("refinement did not exactly partition the original volume");
    }
    return {};
}
} // namespace derivean::world
