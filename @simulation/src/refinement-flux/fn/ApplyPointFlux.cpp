#include "refinement-flux/fn/ApplyPointFlux.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/fn/CheckKineticFlux.hpp"
#include "refinement-flux/fn/ProjectComponentFlux.hpp"
#include "refinement-flux/fn/ProjectContactFlux.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <utility>

namespace derivean::simulation::transfer::detail {
namespace {
using world::MaterialFieldQuantity;

auto gradientKey(const world::MaterialFieldGradient& gradient) {
    return std::pair{gradient.quantity, gradient.component};
}

std::expected<void, std::string> applyField(world::MaterialPointInput& material, const RefinementFluxBasis& basis,
                                            const AffineFluxChange& change, double& amount,
                                            MaterialFieldQuantity quantity, std::uint32_t component = 0) {
    const auto key = std::pair{quantity, component};
    auto& gradients = material.fieldGradients;
    const auto position = std::ranges::lower_bound(gradients, key, {}, gradientKey);
    const bool present = position != gradients.end() && gradientKey(*position) == key;
    auto gradient = present ? position->derivativePerMeter : world::Vector3Double{};
    if (auto result = applyAffineFlux(basis, change, amount, gradient); !result) {
        return result;
    }
    if (gradient == world::Vector3Double{}) {
        if (present) {
            gradients.erase(position);
        }
    } else if (present) {
        position->derivativePerMeter = gradient;
    } else {
        gradients.insert(position, {quantity, component, gradient});
    }
    return {};
}

std::expected<void, std::string> applyComponents(world::MaterialPointInput& material, const PointFluxChange& change) {
    for (const auto& [component, contribution] : change.components) {
        auto& mixture = material.components;
        auto position = std::ranges::lower_bound(mixture, component, {}, &world::ComponentMass::component);
        const bool present = position != mixture.end() && position->component == component;
        if (auto result = checkComponentFlux(
                contribution, change.basis, present ? position->kilograms : 0,
                world::fieldGradient(material.fieldGradients, MaterialFieldQuantity::componentMass, component));
            !result) {
            return result;
        }
        if (!present) {
            position = mixture.insert(position, {component, 0});
        }
        if (auto result = applyField(material, change.basis, contribution.affine, position->kilograms,
                                     MaterialFieldQuantity::componentMass, component);
            !result) {
            return result;
        }
    }
    return {};
}
} // namespace

std::expected<world::MaterialPointInput, std::string> applyPointFlux(const world::MaterialFields& fields,
                                                                     std::uint32_t point,
                                                                     const PointFluxChange& change) {
    const auto components = world::pointComponents(fields, point);
    const auto gradients = world::pointFieldGradients(fields, point);
    const world::MaterialPointInput before{fields.extents[point],
                                           {components.begin(), components.end()},
                                           fields.internalEnergyJoules[point],
                                           fields.momentumKilogramMetersPerSecond[point],
                                           {gradients.begin(), gradients.end()}};
    auto after = before;
    if (auto material = applyComponents(after, change); !material) {
        return std::unexpected(std::move(material.error()));
    }
    if (auto internal = applyField(after, change.basis, change.internalEnergy, after.internalEnergyJoules,
                                   MaterialFieldQuantity::internalEnergy);
        !internal) {
        return std::unexpected(std::move(internal.error()));
    }
    constexpr std::array momentumQuantities{MaterialFieldQuantity::momentumX, MaterialFieldQuantity::momentumY,
                                            MaterialFieldQuantity::momentumZ};
    for (std::size_t axis = 0; axis < momentumQuantities.size(); ++axis) {
        if (auto momentum = applyField(after, change.basis, change.momentum[axis],
                                       after.momentumKilogramMetersPerSecond.*world::coordinateAxes[axis],
                                       momentumQuantities[axis]);
            !momentum) {
            return std::unexpected(std::move(momentum.error()));
        }
    }
    // Geometry is immutable. Reuse the authoritative validation of the rounded inventory and its closed support.
    if (auto validated = world::assembleMaterialFields(std::span(&after, 1), fields.revision); !validated) {
        return std::unexpected(std::move(validated.error()));
    }
    if (auto kinetic = checkKineticFlux(before, after, change.basis, change.kineticEnergy); !kinetic) {
        return std::unexpected(std::move(kinetic.error()));
    }
    return after;
}
} // namespace derivean::simulation::transfer::detail
