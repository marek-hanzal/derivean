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
bool representable(const ExactMaterialFieldNumber& scaled, double rounded) {
    return std::isfinite(rounded) && (rounded != 0 || scaled == 0);
}

double roundExactQuotient(const ExactMaterialFieldNumber& dividend, const ExactMaterialFieldNumber& divisor) {
    if (dividend == 0) {
        return 0;
    }
    // The integer rounding routine needs a positive denominator and accepts an unreduced ratio.
    return roundRatioToBinary64(numerator(dividend) * denominator(divisor), denominator(dividend) * numerator(divisor));
}
} // namespace

std::expected<MaterialFieldSample, std::string> sampleAffineMaterialField(
    const MaterialFields& fields, std::uint32_t point, std::span<const MaterialFieldGradient> gradients,
    const ExactMaterialFieldGeometry& geometry, const ExactMaterialFieldVector& positionMeters) {
    const auto evaluate = [&](double integral, MaterialFieldQuantity quantity, std::uint32_t component = 0) {
        return exactMaterialFieldDensityTimesVolume(integral, fieldGradient(gradients, quantity, component), geometry,
                                                    positionMeters);
    };
    const auto roundDensity = [&](const ExactMaterialFieldNumber& scaled) {
        return roundExactQuotient(scaled, geometry.volumeCubicMeters);
    };
    const auto components = pointComponents(fields, point);
    MaterialFieldSample result{};
    result.components.reserve(components.size());
    ExactMaterialFieldNumber scaledDensity = 0;
    for (const auto& component : components) {
        const auto amount = evaluate(component.kilograms, MaterialFieldQuantity::componentMass, component.component);
        if (amount < 0) {
            return std::unexpected("negative affine component density for component " +
                                   std::to_string(component.component));
        }
        const double rounded = roundDensity(amount);
        if (!representable(amount, rounded)) {
            return std::unexpected("unrepresentable affine component density");
        }
        result.components.push_back({component.component, rounded});
        scaledDensity += amount;
    }
    const auto scaledEnergy = evaluate(fields.internalEnergyJoules[point], MaterialFieldQuantity::internalEnergy);
    const auto momentum = fields.momentumKilogramMetersPerSecond[point];
    const ExactMaterialFieldVector scaledMomentumDensity{
        evaluate(momentum.coordinateX, MaterialFieldQuantity::momentumX),
        evaluate(momentum.coordinateY, MaterialFieldQuantity::momentumY),
        evaluate(momentum.coordinateZ, MaterialFieldQuantity::momentumZ)};
    if (scaledDensity == 0 && (scaledEnergy != 0 || scaledMomentumDensity != ExactMaterialFieldVector{})) {
        return std::unexpected("affine field carries energy or momentum at zero density");
    }
    result.densityKilogramsPerCubicMeter = roundDensity(scaledDensity);
    result.internalEnergyJoulesPerCubicMeter = roundDensity(scaledEnergy);
    if (!representable(scaledDensity, result.densityKilogramsPerCubicMeter)) {
        return std::unexpected("unrepresentable total mass density");
    }
    if (!representable(scaledEnergy, result.internalEnergyJoulesPerCubicMeter)) {
        return std::unexpected("unrepresentable internal energy density");
    }
    Vector3Double velocity{};
    const std::array axes{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};
    for (std::size_t axis = 0; axis < axes.size(); ++axis) {
        const auto coordinate = axes[axis];
        const double roundedMomentum = roundDensity(scaledMomentumDensity[axis]);
        if (!representable(scaledMomentumDensity[axis], roundedMomentum)) {
            return std::unexpected("unrepresentable affine momentum density");
        }
        result.momentumKilogramMetersPerSecondPerCubicMeter.*coordinate = roundedMomentum;
        if (scaledDensity != 0) {
            const double roundedSpeed = roundExactQuotient(scaledMomentumDensity[axis], scaledDensity);
            if (!representable(scaledMomentumDensity[axis], roundedSpeed)) {
                return std::unexpected("unrepresentable affine material velocity");
            }
            velocity.*coordinate = roundedSpeed;
        }
    }
    if (scaledDensity != 0) {
        result.velocityMetersPerSecond = velocity;
    }
    return result;
}

} // namespace derivean::world
