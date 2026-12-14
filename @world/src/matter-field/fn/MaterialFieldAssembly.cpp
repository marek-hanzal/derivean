#include "matter-field/fn/MaterialFieldAssembly.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/SampleAffineMaterialField.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldGradientRange.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::world {
namespace {
std::string validateGradient(const MaterialFieldGradient& gradient, std::span<const ComponentMass> components) {
    if (!finitePosition(gradient.derivativePerMeter)) {
        return "non-finite affine field gradient";
    }
    switch (gradient.quantity) {
    case MaterialFieldQuantity::componentMass:
        if (!std::ranges::binary_search(components, gradient.component, {}, &ComponentMass::component)) {
            return "affine field gradient names a component absent from the point inventory";
        }
        return {};
    case MaterialFieldQuantity::internalEnergy:
    case MaterialFieldQuantity::momentumX:
    case MaterialFieldQuantity::momentumY:
    case MaterialFieldQuantity::momentumZ:
        return gradient.component == 0 ? "" : "non-component affine field gradient must use the default component key";
    }
    return "unknown affine field quantity";
}

auto gradientKey(const MaterialFieldGradient& gradient) {
    return std::pair{gradient.quantity, gradient.component};
}
} // namespace

std::expected<void, std::string> appendMaterialFieldGradients(MaterialFields& fields, std::uint32_t point,
                                                              std::span<const MaterialFieldGradient> source) {
    if (point >= fields.extents.size() || point >= fields.internalEnergyJoules.size() ||
        point >= fields.momentumKilogramMetersPerSecond.size() || fields.componentOffsets.size() <= point ||
        fields.componentOffsets.size() - point < 2) {
        return std::unexpected("affine field gradients require an assembled material point index");
    }
    if (!fields.fieldGradientRanges.empty() && point <= fields.fieldGradientRanges.back().point) {
        return std::unexpected("affine field gradients must be appended in strictly ascending point order");
    }
    const auto offset = fields.componentOffsets[point];
    const auto end = fields.componentOffsets[static_cast<std::size_t>(point) + 1];
    if (offset > end || end > fields.components.size()) {
        return std::unexpected("affine field gradients require a valid component range");
    }
    const auto components = pointComponents(fields, point);
    for (const auto& gradient : source) {
        auto reason = validateGradient(gradient, components);
        if (!reason.empty()) {
            return std::unexpected(std::move(reason));
        }
    }
    std::vector<MaterialFieldGradient> gradients(source.begin(), source.end());
    std::ranges::sort(gradients, {}, gradientKey);
    if (std::ranges::adjacent_find(gradients, {}, gradientKey) != gradients.end()) {
        return std::unexpected("duplicate affine field gradient");
    }
    std::erase_if(gradients, [](const auto& gradient) {
        return gradient.derivativePerMeter == Vector3Double{};
    });
    if (gradients.empty()) {
        return {};
    }

    const auto& extent = fields.extents[point];
    const auto geometry = exactMaterialFieldGeometry(extent);
    if (geometry.volumeCubicMeters == 0) {
        return std::unexpected("unresolvable exact affine material volume");
    }
    // A linear function on a closed tetrahedron takes its extrema at the corners.
    for (std::size_t corner = 0; corner < extent.cornersMeters.size(); ++corner) {
        auto result = sampleAffineMaterialField(fields, point, gradients, geometry,
                                                exactMaterialFieldPosition(extent.cornersMeters[corner]));
        if (!result) {
            return std::unexpected("corner " + std::to_string(corner) + ": " + result.error());
        }
    }
    if (gradients.size() > fields.fieldGradients.max_size() - fields.fieldGradients.size()) {
        return std::unexpected("affine field gradient storage exhausted");
    }

    fields.fieldGradientRanges.push_back({point, fields.fieldGradients.size(), gradients.size()});
    fields.fieldGradients.insert(fields.fieldGradients.end(), gradients.begin(), gradients.end());
    return {};
}
} // namespace derivean::world
