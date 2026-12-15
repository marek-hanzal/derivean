#include "matter/fn/MaterialFields.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/MaterialFieldAssembly.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldGradientRange.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "matter/schema/PointProperties.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <memory>
#include <span>
#include <string>

namespace derivean::world {

std::span<const ComponentMass> pointComponents(const MaterialFields& fields, std::size_t point) {
    const auto offset = fields.componentOffsets.at(point);
    return std::span(fields.components).subspan(offset, fields.componentOffsets.at(point + 1) - offset);
}

PointProperties pointProperties(const MaterialFields& fields, std::uint32_t point) {
    const double mass = componentMassKilograms(pointComponents(fields, point));
    const double volume = materialVolumeCubicMeters(fields.extents.at(point));
    const auto momentum = fields.momentumKilogramMetersPerSecond.at(point);
    return {point,
            volume,
            mass,
            mass / volume,
            {momentum.coordinateX / mass, momentum.coordinateY / mass, momentum.coordinateZ / mass}};
}

std::size_t materialStorageBytes(const MaterialFields& fields) {
    return sizeof(fields) + fields.extents.capacity() * sizeof(MaterialVolume) +
           fields.componentOffsets.capacity() * sizeof(std::size_t) +
           fields.components.capacity() * sizeof(ComponentMass) +
           fields.internalEnergyJoules.capacity() * sizeof(double) +
           fields.momentumKilogramMetersPerSecond.capacity() * sizeof(Vector3Double) +
           fields.fieldGradientRanges.capacity() * sizeof(MaterialFieldGradientRange) +
           fields.fieldGradients.capacity() * sizeof(MaterialFieldGradient);
}

std::size_t fieldPayloadBytes(const MaterialFields& fields) {
    return fields.extents.size() * sizeof(MaterialVolume) + fields.componentOffsets.size() * sizeof(std::size_t) +
           fields.components.size() * sizeof(ComponentMass) + fields.internalEnergyJoules.size() * sizeof(double) +
           fields.momentumKilogramMetersPerSecond.size() * sizeof(Vector3Double) +
           fields.fieldGradientRanges.size() * sizeof(MaterialFieldGradientRange) +
           fields.fieldGradients.size() * sizeof(MaterialFieldGradient);
}

namespace {
std::string validateMaterialPoint(const MaterialFields& fields, std::uint32_t point) {
    const auto& extent = fields.extents[point];
    const auto momentum = fields.momentumKilogramMetersPerSecond[point];
    for (const auto& corner : extent.cornersMeters) {
        if (!finitePosition(corner)) {
            return "non-finite corner in meters";
        }
    }
    const auto bounds = volumeBounds(extent);
    const double volume = materialVolumeCubicMeters(extent);
    const double length = computeVectorLength(subtractVectors(bounds.upperMeters, bounds.lowerMeters));
    if (!validBox(bounds) || !std::isfinite(volume) ||
        volume <= 32 * std::numeric_limits<double>::epsilon() * length * length * length) {
        return "zero, unresolvable or non-finite material volume";
    }
    if (!std::isfinite(fields.internalEnergyJoules[point]) || !finitePosition(momentum)) {
        return "non-finite energy or momentum";
    }
    const auto components = pointComponents(fields, point);
    for (const auto& component : components) {
        if (!std::isfinite(component.kilograms) || component.kilograms < 0) {
            return "negative or non-finite component mass";
        }
    }
    const double mass = componentMassKilograms(components);
    if (!(mass > 0) || !std::isfinite(mass) || !std::isfinite(mass / volume) || !(mass / volume > 0)) {
        return "material points require positive finite mass and density";
    }
    const std::array coordinates{momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ};
    for (const double coordinate : coordinates) {
        const double velocity = coordinate / mass;
        if (!std::isfinite(velocity) || (velocity == 0 && coordinate != 0)) {
            return "unrepresentable point velocity";
        }
    }
    return {};
}
} // namespace

std::expected<std::shared_ptr<const MaterialFields>, std::string> assembleMaterialFields(
    std::span<const MaterialPointInput> input, std::uint64_t revision) {
    if (input.size() > std::numeric_limits<std::uint32_t>::max()) {
        return std::unexpected("too many material points");
    }
    auto fields = std::make_shared<MaterialFields>();
    fields->revision = revision;
    fields->extents.reserve(input.size());
    fields->momentumKilogramMetersPerSecond.reserve(input.size());
    fields->internalEnergyJoules.reserve(input.size());
    fields->componentOffsets.reserve(input.size() + 1);
    fields->componentOffsets.push_back(0);
    std::size_t componentCount = 0;
    for (const auto& source : input) {
        if (source.components.size() > fields->components.max_size() - componentCount) {
            return std::unexpected("component storage exhausted");
        }
        componentCount += source.components.size();
    }
    fields->components.reserve(componentCount);
    for (const auto& source : input) {
        const auto point = static_cast<std::uint32_t>(fields->extents.size());
        const auto start = fields->components.size();
        fields->components.insert(fields->components.end(), source.components.begin(), source.components.end());
        auto mixture = std::span(fields->components).subspan(start);
        std::ranges::sort(mixture, {}, &ComponentMass::component);
        if (std::ranges::adjacent_find(mixture, {}, &ComponentMass::component) != mixture.end()) {
            return std::unexpected("duplicate component in point " + std::to_string(point));
        }
        fields->componentOffsets.push_back(fields->components.size());
        fields->extents.push_back(source.extent);
        fields->internalEnergyJoules.push_back(source.internalEnergyJoules);
        fields->momentumKilogramMetersPerSecond.push_back(source.momentumKilogramMetersPerSecond);
        // Validate the same component order that a committed point query will sum.
        const auto reason = validateMaterialPoint(*fields, point);
        if (!reason.empty()) {
            return std::unexpected("point " + std::to_string(point) + ": " + reason);
        }
        if (!source.fieldGradients.empty()) {
            const auto gradients = appendMaterialFieldGradients(*fields, point, source.fieldGradients);
            if (!gradients) {
                return std::unexpected("point " + std::to_string(point) + ": " + gradients.error());
            }
        }
    }
    return fields;
}
} // namespace derivean::world
