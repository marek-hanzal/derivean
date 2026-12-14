#include "matter-field/fn/SampleAffineMaterialField.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::world {
namespace {
bool representable(const ExactMaterialFieldNumber& exact, double rounded) {
    return std::isfinite(rounded) && (rounded != 0 || exact == 0);
}
} // namespace

std::expected<MaterialFieldSample, std::string> sampleAffineMaterialField(
    const MaterialFields& fields, std::uint32_t point, std::span<const MaterialFieldGradient> gradients,
    const ExactMaterialFieldGeometry& geometry, const ExactMaterialFieldVector& positionMeters) {
    const auto evaluate = [&](double integral, MaterialFieldQuantity quantity, std::uint32_t component = 0) {
        return exactMaterialFieldDensity(integral, fieldGradient(gradients, quantity, component), geometry,
                                         positionMeters);
    };
    const auto components = pointComponents(fields, point);
    MaterialFieldSample result{};
    result.components.reserve(components.size());
    ExactMaterialFieldNumber density = 0;
    for (const auto& component : components) {
        const auto amount = evaluate(component.kilograms, MaterialFieldQuantity::componentMass, component.component);
        if (amount < 0) {
            return std::unexpected("negative affine component density for component " +
                                   std::to_string(component.component));
        }
        const double rounded = roundRationalToBinary64(amount);
        if (!representable(amount, rounded)) {
            return std::unexpected("unrepresentable affine component density");
        }
        result.components.push_back({component.component, rounded});
        density += amount;
    }
    const auto energy = evaluate(fields.internalEnergyJoules[point], MaterialFieldQuantity::internalEnergy);
    const auto momentum = fields.momentumKilogramMetersPerSecond[point];
    const ExactMaterialFieldVector momentumDensity{evaluate(momentum.coordinateX, MaterialFieldQuantity::momentumX),
                                                   evaluate(momentum.coordinateY, MaterialFieldQuantity::momentumY),
                                                   evaluate(momentum.coordinateZ, MaterialFieldQuantity::momentumZ)};
    if (density == 0 && (energy != 0 || momentumDensity != ExactMaterialFieldVector{})) {
        return std::unexpected("affine field carries energy or momentum at zero density");
    }
    result.densityKilogramsPerCubicMeter = roundRationalToBinary64(density);
    result.internalEnergyJoulesPerCubicMeter = roundRationalToBinary64(energy);
    if (!representable(density, result.densityKilogramsPerCubicMeter)) {
        return std::unexpected("unrepresentable total mass density");
    }
    if (!representable(energy, result.internalEnergyJoulesPerCubicMeter)) {
        return std::unexpected("unrepresentable internal energy density");
    }
    Vector3Double velocity{};
    const std::array axes{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};
    for (std::size_t axis = 0; axis < axes.size(); ++axis) {
        const auto coordinate = axes[axis];
        const double roundedMomentum = roundRationalToBinary64(momentumDensity[axis]);
        if (!representable(momentumDensity[axis], roundedMomentum)) {
            return std::unexpected("unrepresentable affine momentum density");
        }
        result.momentumKilogramMetersPerSecondPerCubicMeter.*coordinate = roundedMomentum;
        if (density != 0) {
            const ExactMaterialFieldNumber speed = momentumDensity[axis] / density;
            const double roundedSpeed = roundRationalToBinary64(speed);
            if (!representable(speed, roundedSpeed)) {
                return std::unexpected("unrepresentable affine material velocity");
            }
            velocity.*coordinate = roundedSpeed;
        }
    }
    if (density != 0) {
        result.velocityMetersPerSecond = velocity;
    }
    return result;
}

} // namespace derivean::world
