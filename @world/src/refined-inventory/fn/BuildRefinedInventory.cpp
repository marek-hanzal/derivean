#include "refined-inventory/fn/BuildRefinedInventory.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldGradientRange.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <stdexcept>
#include <vector>

namespace derivean::world {
namespace {
template <typename Element>
std::vector<Element> copyWithRoom(const std::vector<Element>& source, std::size_t additionalElements) {
    std::vector<Element> result;
    if (additionalElements > result.max_size() - source.size()) {
        throw std::length_error("refinement storage capacity exceeded");
    }
    result.reserve(source.size() + additionalElements);
    result.insert(result.end(), source.begin(), source.end());
    return result;
}

void replaceOwner(MaterialFields& fields, std::uint32_t owner, const MaterialFields& children, std::uint32_t child) {
    fields.extents[owner] = children.extents[child];
    fields.internalEnergyJoules[owner] = children.internalEnergyJoules[child];
    fields.momentumKilogramMetersPerSecond[owner] = children.momentumKilogramMetersPerSecond[child];
    auto components = std::span(fields.components).subspan(fields.componentOffsets[owner]);
    std::ranges::copy(pointComponents(children, child), components.begin());
}

void appendOwner(MaterialFields& fields, const MaterialFields& children, std::uint32_t child) {
    const auto point = static_cast<std::uint32_t>(fields.extents.size());
    fields.extents.push_back(children.extents[child]);
    fields.internalEnergyJoules.push_back(children.internalEnergyJoules[child]);
    fields.momentumKilogramMetersPerSecond.push_back(children.momentumKilogramMetersPerSecond[child]);
    const auto components = pointComponents(children, child);
    fields.components.insert(fields.components.end(), components.begin(), components.end());
    fields.componentOffsets.push_back(fields.components.size());
    const auto gradients = pointFieldGradients(children, child);
    if (!gradients.empty()) {
        fields.fieldGradientRanges.push_back({point, fields.fieldGradients.size(), gradients.size()});
        fields.fieldGradients.insert(fields.fieldGradients.end(), gradients.begin(), gradients.end());
    }
}
} // namespace

std::shared_ptr<const MaterialFields> buildRefinedInventory(const MaterialFields& source,
                                                            std::span<const std::uint32_t> owners,
                                                            const MaterialFields& children) {
    auto fields = std::make_shared<MaterialFields>(MaterialFields{
        source.revision,
        copyWithRoom(source.extents, owners.size()),
        copyWithRoom(source.componentOffsets, owners.size()),
        copyWithRoom(source.components, children.components.size() / 2),
        copyWithRoom(source.internalEnergyJoules, owners.size()),
        copyWithRoom(source.momentumKilogramMetersPerSecond, owners.size()),
        copyWithRoom(source.fieldGradientRanges, children.fieldGradientRanges.size() / 2),
        copyWithRoom(source.fieldGradients, children.fieldGradients.size() / 2),
    });
    for (std::size_t index = 0; index < owners.size(); ++index) {
        const auto first = static_cast<std::uint32_t>(2 * index);
        replaceOwner(*fields, owners[index], children, first);
        appendOwner(*fields, children, first + 1);
    }
    return fields;
}

std::size_t fieldPayloadBytes(const MaterialFields& fields) {
    return fields.extents.size() * sizeof(MaterialVolume) + fields.componentOffsets.size() * sizeof(std::size_t) +
           fields.components.size() * sizeof(ComponentMass) + fields.internalEnergyJoules.size() * sizeof(double) +
           fields.momentumKilogramMetersPerSecond.size() * sizeof(Vector3Double) +
           fields.fieldGradientRanges.size() * sizeof(MaterialFieldGradientRange) +
           fields.fieldGradients.size() * sizeof(MaterialFieldGradient);
}
} // namespace derivean::world
