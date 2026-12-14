#include "motion-balance-integral/fn/MeasureOwnerMotion.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/fn/UniformComponentDensities.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "motion-balance/constant/BalanceAccuracy.hpp"
#include "refinement-flux/fn/CheckKineticFlux.hpp"
#include "refinement-flux/fn/MeasurePointFlux.hpp"
#include "refinement-flux/fn/ProjectContactFlux.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::motion::detail {
namespace {
using world::MaterialFieldQuantity;
using world::Vector3Double;
using Gradients = std::span<const world::MaterialFieldGradient>;

bool validGradients(const world::MaterialFields& fields) {
    std::size_t nextOffset = 0;
    std::size_t nextPoint = 0;
    for (const auto& range : fields.fieldGradientRanges) {
        if (range.point < nextPoint || range.point >= fields.extents.size() || range.offset != nextOffset ||
            range.count == 0 || range.count > fields.fieldGradients.size() - nextOffset) {
            return false;
        }
        nextOffset += range.count;
        nextPoint = static_cast<std::size_t>(range.point) + 1;
    }
    return nextOffset == fields.fieldGradients.size() &&
           std::ranges::all_of(fields.fieldGradients, [](const auto& gradient) {
               return world::finitePosition(gradient.derivativePerMeter);
           });
}

// S09e integrates the rational kinetic density and also resolves ill-conditioned affine geometry exactly.
std::expected<void, std::string> measureWithExactGeometry(OwnerMotion& result, const world::MaterialFields& fields,
                                                          std::uint32_t point, Gradients gradients) {
    result.maximumMomentumVariationKilogramMetersPerSecond = 0;
    const auto components = world::pointComponents(fields, point);
    const world::MaterialPointInput input{fields.extents[point],
                                          {components.begin(), components.end()},
                                          fields.internalEnergyJoules[point],
                                          fields.momentumKilogramMetersPerSecond[point],
                                          {gradients.begin(), gradients.end()}};
    const auto basis = transfer::detail::refinementFluxBasis(input.extent);
    const auto state = transfer::detail::measurePointFlux(input, basis, {});
    if (!state || std::ranges::any_of(state->densities, [](const auto& density) {
            return density < 0;
        })) {
        return std::unexpected("invalid affine mass or momentum density");
    }
    const auto& volume = basis.geometry.volumeCubicMeters;
    const auto energy = transfer::detail::encloseKineticFlux(*state, volume);
    if (!transfer::detail::checkKineticFlux(energy, energy, 0, 0)) {
        return std::unexpected("unresolved kinetic energy integral in J");
    }
    const world::ExactMaterialFieldNumber bulk =
        world::faceDotProduct(state->momentum, state->momentum) / (2 * state->mass);
    result.bulkKineticEnergyJoules = world::roundRationalToBinary64(bulk);
    const world::ExactMaterialFieldNumber relative = (energy.lower + energy.upper) / 2 - bulk;
    result.relativeKineticEnergyJoules = world::roundRationalToBinary64(relative);
    if (relative < 0 || (relative > 0 && result.relativeKineticEnergyJoules == 0)) {
        return std::unexpected("unrepresentable affine kinetic energy in J");
    }
    world::ExactPosition firstMoment{}, angularMomentum{};
    for (std::size_t corner = 0; corner < basis.cornerOffsets.size(); ++corner) {
        const auto& offset = basis.cornerOffsets[corner];
        const auto& momentumDensity = state->momentumDensities[corner];
        const auto moment = world::faceCrossProduct(offset, momentumDensity);
        world::ExactPosition variation;
        for (std::size_t axis = 0; axis < offset.size(); ++axis) {
            firstMoment[axis] += volume * offset[axis] * state->densities[corner] / 20;
            angularMomentum[axis] += volume * moment[axis] / 20;
            variation[axis] = volume * momentumDensity[axis] - state->momentum[axis];
        }
        result.maximumMomentumVariationKilogramMetersPerSecond =
            std::max(result.maximumMomentumVariationKilogramMetersPerSecond,
                     world::computeVectorLength(world::roundExactPosition(variation)));
    }
    result.massMomentAboutCentroidKilogramMeters = world::roundExactPosition(firstMoment);
    result.angularMomentumAboutCentroidKilogramSquareMetersPerSecond = world::roundExactPosition(angularMomentum);
    return {};
}

bool measureUniformDensity(OwnerMotion& result, const world::MaterialVolume& extent, double volume,
                           Gradients gradients) {
    // A triple product contains six products bounded by the box volume. Reserve at most
    // one eighth of the S09 budget for each of the determinant and the corner projection.
    const auto bounds = world::volumeBounds(extent);
    constexpr double cancellationLimit = relativeBalanceTolerance / (8 * storageTolerance);
    if (world::boxVolume(bounds) > cancellationLimit * volume) {
        return false;
    }
    const auto gradientX = world::fieldGradient(gradients, MaterialFieldQuantity::momentumX);
    const auto gradientY = world::fieldGradient(gradients, MaterialFieldQuantity::momentumY);
    const auto gradientZ = world::fieldGradient(gradients, MaterialFieldQuantity::momentumZ);
    // Powell and Abel 3.3, evaluated about the vertex mean in an owner-local frame.
    const auto anchor = extent.cornersMeters.front();
    Vector3Double center{};
    for (const auto corner : extent.cornersMeters) {
        center = world::addVectors(center, world::scaleVector(world::subtractVectors(corner, anchor), 0.25));
    }
    for (const auto corner : extent.cornersMeters) {
        const auto offset = world::subtractVectors(world::subtractVectors(corner, anchor), center);
        const Vector3Double variation{volume * world::computeDotProduct(gradientX, offset),
                                      volume * world::computeDotProduct(gradientY, offset),
                                      volume * world::computeDotProduct(gradientZ, offset)};
        const Vector3Double velocity{variation.coordinateX / result.massKilograms,
                                     variation.coordinateY / result.massKilograms,
                                     variation.coordinateZ / result.massKilograms};
        result.relativeKineticEnergyJoules += world::computeDotProduct(variation, velocity) / 40;
        auto& moment = result.angularMomentumAboutCentroidKilogramSquareMetersPerSecond;
        moment = world::addVectors(moment, world::scaleVector(world::computeCrossProduct(offset, variation), 1.0 / 20));
        result.maximumMomentumVariationKilogramMetersPerSecond =
            std::max(result.maximumMomentumVariationKilogramMetersPerSecond, world::computeVectorLength(variation));
    }
    const auto width = world::subtractVectors(bounds.upperMeters, bounds.lowerMeters);
    const auto projectionScale = [&](Vector3Double gradient) {
        return volume * (std::abs(gradient.coordinateX) * width.coordinateX +
                         std::abs(gradient.coordinateY) * width.coordinateY +
                         std::abs(gradient.coordinateZ) * width.coordinateZ);
    };
    const double scale = std::max({projectionScale(gradientX), projectionScale(gradientY), projectionScale(gradientZ)});
    return scale <= cancellationLimit * result.maximumMomentumVariationKilogramMetersPerSecond &&
           (scale == 0 || result.relativeKineticEnergyJoules > 0);
}
} // namespace

bool validMotionColumns(const world::MaterialFields& fields) {
    const auto count = fields.extents.size();
    return count != 0 && count <= std::numeric_limits<std::uint32_t>::max() &&
           fields.momentumKilogramMetersPerSecond.size() == count && fields.internalEnergyJoules.size() == count &&
           fields.componentOffsets.size() == count + 1 && fields.componentOffsets.front() == 0 &&
           fields.componentOffsets.back() == fields.components.size() &&
           std::ranges::is_sorted(fields.componentOffsets) && validGradients(fields);
}

std::expected<OwnerMotion, std::string> measureOwnerMotion(const world::MaterialFields& fields, std::uint32_t point) {
    const auto& extent = fields.extents[point];
    const auto volume = world::materialVolumeCubicMeters(extent);
    const auto components = world::pointComponents(fields, point);
    OwnerMotion result;
    result.massKilograms = world::componentMassKilograms(components);
    const auto mass = result.massKilograms;
    const auto momentum = fields.momentumKilogramMetersPerSecond[point];
    if (!(volume > 0) || !std::isfinite(volume) || !(mass > 0) || !std::isfinite(mass) ||
        !world::finitePosition(momentum) || !std::isfinite(fields.internalEnergyJoules[point]) ||
        std::ranges::any_of(components, [](const auto& component) {
            return component.kilograms < 0;
        })) {
        return std::unexpected("invalid mass, volume, momentum or internal energy");
    }

    const auto gradients = world::pointFieldGradients(fields, point);
    if (world::hasOnlyNonMassGradients(gradients) &&
        (gradients.empty() || measureUniformDensity(result, extent, volume, gradients))) {
        const Vector3Double velocity{momentum.coordinateX / mass, momentum.coordinateY / mass,
                                     momentum.coordinateZ / mass};
        result.bulkKineticEnergyJoules = world::computeDotProduct(world::scaleVector(momentum, 0.5), velocity);
    } else if (auto measured = measureWithExactGeometry(result, fields, point, gradients); !measured) {
        return std::unexpected(measured.error());
    }
    if (!std::isfinite(result.bulkKineticEnergyJoules) || !std::isfinite(result.relativeKineticEnergyJoules) ||
        (momentum != Vector3Double{} && result.bulkKineticEnergyJoules == 0) ||
        !std::isfinite(result.maximumMomentumVariationKilogramMetersPerSecond) ||
        !world::finitePosition(result.angularMomentumAboutCentroidKilogramSquareMetersPerSecond) ||
        !world::finitePosition(result.massMomentAboutCentroidKilogramMeters)) {
        return std::unexpected("unrepresentable moment or kinetic energy");
    }
    return result;
}
} // namespace derivean::simulation::motion::detail
