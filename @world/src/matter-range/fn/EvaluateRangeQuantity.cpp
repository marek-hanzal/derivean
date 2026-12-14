#include "matter-range/fn/EvaluateRangeQuantity.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/ComponentMass.hpp"
#include <algorithm>

namespace derivean::world {
namespace {

ExactMaterialFieldNumber densityAt(std::span<const ComponentMass> components,
                                   std::span<const MaterialFieldGradient> gradients,
                                   const ExactMaterialFieldGeometry& geometry,
                                   const ExactMaterialFieldVector& position) {
    ExactMaterialFieldNumber result;
    for (const auto& component : components) {
        result += exactMaterialFieldDensity(
            component.kilograms, fieldGradient(gradients, MaterialFieldQuantity::componentMass, component.component),
            geometry, position);
    }
    return result;
}

ExactMaterialFieldNumber componentDensityAt(std::span<const ComponentMass> components,
                                            std::span<const MaterialFieldGradient> gradients,
                                            const ExactMaterialFieldGeometry& geometry,
                                            const ExactMaterialFieldVector& position, std::uint32_t component) {
    const auto entry = std::ranges::lower_bound(components, component, {}, &ComponentMass::component);
    if (entry == components.end() || entry->component != component) {
        return 0;
    }
    return exactMaterialFieldDensity(entry->kilograms,
                                     fieldGradient(gradients, MaterialFieldQuantity::componentMass, component),
                                     geometry, position);
}

} // namespace

std::expected<std::optional<ExactMaterialFieldNumber>, std::string_view> evaluateRangeQuantity(
    const MaterialFields& fields, std::uint32_t point, std::span<const MaterialFieldGradient> gradients,
    const ExactMaterialFieldGeometry& geometry, const ExactMaterialFieldVector& position, const RangeRequest& request) {
    const auto components = pointComponents(fields, point);
    const auto evaluate = [&](double integral, MaterialFieldQuantity quantity) {
        return exactMaterialFieldDensity(integral, fieldGradient(gradients, quantity), geometry, position);
    };
    const auto ratio = [&](const ExactMaterialFieldNumber& numerator)
        -> std::expected<std::optional<ExactMaterialFieldNumber>, std::string_view> {
        const auto density = densityAt(components, gradients, geometry, position);
        if (density > 0) {
            return ExactMaterialFieldNumber(numerator / density);
        }
        // A zero denominator and numerator contribute zero weight to every defined ratio in the hull.
        if (density == 0 && numerator == 0) {
            return std::nullopt;
        }
        return std::unexpected("no finite ratio enclosure from the incident material traces");
    };
    const auto momentum = fields.momentumKilogramMetersPerSecond[point];
    switch (request.quantity) {
    case RangeQuantity::density:
        return densityAt(components, gradients, geometry, position);
    case RangeQuantity::componentDensity:
        return componentDensityAt(components, gradients, geometry, position, request.component);
    case RangeQuantity::componentMassFraction:
        return ratio(componentDensityAt(components, gradients, geometry, position, request.component));
    case RangeQuantity::internalEnergyDensity:
        return evaluate(fields.internalEnergyJoules[point], MaterialFieldQuantity::internalEnergy);
    case RangeQuantity::momentumDensityX:
        return evaluate(momentum.coordinateX, MaterialFieldQuantity::momentumX);
    case RangeQuantity::momentumDensityY:
        return evaluate(momentum.coordinateY, MaterialFieldQuantity::momentumY);
    case RangeQuantity::momentumDensityZ:
        return evaluate(momentum.coordinateZ, MaterialFieldQuantity::momentumZ);
    case RangeQuantity::velocityX:
        return ratio(evaluate(momentum.coordinateX, MaterialFieldQuantity::momentumX));
    case RangeQuantity::velocityY:
        return ratio(evaluate(momentum.coordinateY, MaterialFieldQuantity::momentumY));
    case RangeQuantity::velocityZ:
        return ratio(evaluate(momentum.coordinateZ, MaterialFieldQuantity::momentumZ));
    case RangeQuantity::pressure:
    case RangeQuantity::temperature:
        return std::unexpected("no certified constitutive enclosure for the requested quantity");
    }
    return std::unexpected("unknown range quantity");
}
} // namespace derivean::world
