#include "matter-field/fn/SampleUniformMaterialField.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "world-time/fn/ExactSum.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>

namespace derivean::world {
namespace {

double checkedSum(double left, double right, bool& exact) {
    const auto [sum, residual] = exactSum(left, right);
    exact = exact && std::isfinite(sum) && residual == 0;
    return sum;
}

double checkedProduct(double left, double right, bool& exact) {
    const double product = left * right;
    // A nonzero binary64 product can have 106 bits before rounding. For a rounded product
    // of magnitude at least 2^-968, all possible trailing bits fit in binary64, even across a binade boundary.
    // IEEE 754-2019 and ISO N1570 §7.12.13.1 (credits.md).
    constexpr double smallestProductWithRepresentableResidual = 0x1p-968;
    if (left != 0 && right != 0) {
        exact = exact && std::isfinite(product) && std::abs(product) >= smallestProductWithRepresentableResidual &&
                std::fma(left, right, -product) == 0;
    }
    return product;
}

double checkedDeterminant(const MaterialVolume& extent, bool& exact) {
    const auto& corners = extent.cornersMeters;
    const auto& anchor = corners.front();
    const auto edge = [&](Vector3Double corner) {
        return Vector3Double{checkedSum(corner.coordinateX, -anchor.coordinateX, exact),
                             checkedSum(corner.coordinateY, -anchor.coordinateY, exact),
                             checkedSum(corner.coordinateZ, -anchor.coordinateZ, exact)};
    };
    const auto first = edge(corners[1]);
    const auto second = edge(corners[2]);
    const auto third = edge(corners[3]);
    const auto minor = [&](double firstLeft, double firstRight, double secondLeft, double secondRight) {
        const double left = checkedProduct(firstLeft, firstRight, exact);
        const double right = checkedProduct(secondLeft, secondRight, exact);
        return checkedSum(left, -right, exact);
    };
    const double firstProduct = checkedProduct(
        first.coordinateX, minor(second.coordinateY, third.coordinateZ, second.coordinateZ, third.coordinateY), exact);
    const double secondProduct = checkedProduct(
        first.coordinateY, minor(second.coordinateZ, third.coordinateX, second.coordinateX, third.coordinateZ), exact);
    const double thirdProduct = checkedProduct(
        first.coordinateZ, minor(second.coordinateX, third.coordinateY, second.coordinateY, third.coordinateX), exact);
    return std::abs(checkedSum(checkedSum(firstProduct, secondProduct, exact), thirdProduct, exact));
}

double checkedQuotient(double numerator, double denominator, bool& representable) {
    const double quotient = numerator / denominator;
    representable = representable && std::isfinite(quotient) && (quotient != 0 || numerator == 0);
    return quotient;
}

} // namespace

std::optional<MaterialFieldSample> sampleUniformMaterialField(const MaterialFields& fields, std::uint32_t point) {
    bool exact = true;
    const double determinant = checkedDeterminant(fields.extents[point], exact);
    if (!exact || determinant == 0) {
        return std::nullopt;
    }

    MaterialFieldSample result{};
    const auto components = pointComponents(fields, point);
    result.components.reserve(components.size());
    const auto density = [&](double integral) {
        // Divide by the determinant using 6 * integral to avoid rounding determinant / 6 first.
        return checkedQuotient(checkedProduct(integral, 6, exact), determinant, exact);
    };
    double mass = 0;
    for (const auto& component : components) {
        result.components.push_back({component.component, density(component.kilograms)});
        mass = checkedSum(mass, component.kilograms, exact);
    }
    result.densityKilogramsPerCubicMeter = density(mass);
    result.internalEnergyJoulesPerCubicMeter = density(fields.internalEnergyJoules[point]);
    const auto momentum = fields.momentumKilogramMetersPerSecond[point];
    result.momentumKilogramMetersPerSecondPerCubicMeter = {density(momentum.coordinateX), density(momentum.coordinateY),
                                                           density(momentum.coordinateZ)};
    result.velocityMetersPerSecond = Vector3Double{checkedQuotient(momentum.coordinateX, mass, exact),
                                                   checkedQuotient(momentum.coordinateY, mass, exact),
                                                   checkedQuotient(momentum.coordinateZ, mass, exact)};
    if (!exact) {
        return std::nullopt;
    }
    return result;
}
} // namespace derivean::world
