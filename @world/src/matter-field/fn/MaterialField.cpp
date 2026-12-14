#include "matter-field/fn/MaterialField.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/SampleAffineMaterialField.hpp"
#include "matter-field/schema/MaterialFieldGradientRange.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::world {
bool hasMaterialFieldGradients(const MaterialFields& fields) {
    return !fields.fieldGradientRanges.empty();
}

std::span<const MaterialFieldGradient> pointFieldGradients(const MaterialFields& fields, std::uint32_t point) {
    const auto& ranges = fields.fieldGradientRanges;
    const auto range = std::ranges::lower_bound(ranges, point, {}, &MaterialFieldGradientRange::point);
    if (range == ranges.end() || range->point != point) {
        return {};
    }
    return std::span(fields.fieldGradients).subspan(range->offset, range->count);
}

Vector3Double fieldGradient(std::span<const MaterialFieldGradient> gradients, MaterialFieldQuantity quantity,
                            std::uint32_t component) {
    const auto key = std::pair{quantity, component};
    const auto gradientKey = [](const MaterialFieldGradient& gradient) {
        return std::pair{gradient.quantity, gradient.component};
    };
    const auto gradient = std::ranges::lower_bound(gradients, key, {}, gradientKey);
    return gradient != gradients.end() && gradientKey(*gradient) == key ? gradient->derivativePerMeter
                                                                        : Vector3Double{};
}

Vector3Double materialFieldCentroidOffsetMeters(const MaterialVolume& extent) {
    const auto& corners = extent.cornersMeters;
    Vector3Double offset{};
    for (const auto& corner : corners) {
        offset = addVectors(offset, scaleVector(subtractVectors(corner, corners.front()), 0.25));
    }
    return offset;
}

Vector3Double materialFieldOffsetMeters(const MaterialVolume& extent, Vector3Double positionMeters) {
    return subtractVectors(subtractVectors(positionMeters, extent.cornersMeters.front()),
                           materialFieldCentroidOffsetMeters(extent));
}

namespace {
std::expected<MaterialFieldSample, std::string> sampleUniformField(const MaterialFields& fields, std::uint32_t point) {
    const auto properties = pointProperties(fields, point);
    const double volume = properties.volumeCubicMeters;
    const auto momentum = fields.momentumKilogramMetersPerSecond[point];
    MaterialFieldSample result{
        .components = {},
        .densityKilogramsPerCubicMeter = properties.densityKilogramsPerCubicMeter,
        .internalEnergyJoulesPerCubicMeter = fields.internalEnergyJoules[point] / volume,
        .momentumKilogramMetersPerSecondPerCubicMeter = {momentum.coordinateX / volume, momentum.coordinateY / volume,
                                                         momentum.coordinateZ / volume},
        .velocityMetersPerSecond = properties.velocityMetersPerSecond,
    };
    if (!std::isfinite(result.internalEnergyJoulesPerCubicMeter) ||
        !finitePosition(result.momentumKilogramMetersPerSecondPerCubicMeter)) {
        return std::unexpected("unrepresentable uniform energy or momentum density");
    }
    const auto components = pointComponents(fields, point);
    result.components.reserve(components.size());
    for (const auto& component : components) {
        result.components.push_back({component.component, component.kilograms / volume});
    }
    return result;
}
} // namespace

std::expected<MaterialFieldSample, std::string> sampleMaterialField(const MaterialFields& fields, std::uint32_t point,
                                                                    Vector3Double positionMeters) {
    if (point >= fields.extents.size() || !finitePosition(positionMeters)) {
        return std::unexpected("material field sample requires a known owner and a finite position");
    }
    if (pointFieldGradients(fields, point).empty()) {
        return sampleUniformField(fields, point);
    }
    return sampleExactMaterialField(fields, point, exactMaterialFieldPosition(positionMeters));
}

std::expected<MaterialFieldSample, std::string> sampleExactMaterialField(
    const MaterialFields& fields, std::uint32_t point, const ExactMaterialFieldVector& positionMeters) {
    if (point >= fields.extents.size()) {
        return std::unexpected("material field sample requires a known owner");
    }
    const auto gradients = pointFieldGradients(fields, point);
    if (gradients.empty()) {
        return sampleUniformField(fields, point);
    }
    const auto geometry = exactMaterialFieldGeometry(fields.extents[point]);
    return sampleAffineMaterialField(fields, point, gradients, geometry, positionMeters);
}
} // namespace derivean::world
