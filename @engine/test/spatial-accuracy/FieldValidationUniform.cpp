#include "FieldValidationUniform.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/fn/SampleUniformMaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <format>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy {
namespace {
constexpr std::uint32_t component = 17;

void require(bool passed, std::string_view failure) {
    if (!passed) {
        throw std::runtime_error(std::format("{}", failure));
    }
}

void requireExact(double actual, double expected, std::string_view quantity) {
    require(actual == expected, std::format("{}: actual {:.17g}, expected {:.17g}", quantity, actual, expected));
}

void checkUniformPaths() {
    const std::array corners{world::Vector3Double{}, world::Vector3Double{1, 0, 0}, world::Vector3Double{0, 1, 0},
                             world::Vector3Double{0, 0, 1}};
    world::MaterialPointInput input{{corners}, {{component, 1}, {component + 1, 0.5}}, -1, {1, 0, 0}};
    const auto assemble = [&] {
        const auto assembled = world::assembleMaterialFields(std::span{&input, 1}, 15);
        require(assembled.has_value(), assembled ? "" : assembled.error());
        return *assembled;
    };
    const auto fastFields = assemble();
    const auto fast = world::sampleUniformMaterialField(*fastFields, 0);
    require(fast.has_value(), "exact determinant, component sum and scaled numerators must use the fast path");
    requireExact(fast->densityKilogramsPerCubicMeter, 9, "fast total density (kg/m^3)");
    requireExact(fast->internalEnergyJoulesPerCubicMeter, -6, "fast internal energy density (J/m^3)");

    input.internalEnergyJoules = 0.1;
    const auto numeratorFields = assemble();
    require(!world::sampleUniformMaterialField(*numeratorFields, 0),
            "rounding of 6 times energy must use exact fallback");
    const auto numerator = world::sampleMaterialField(*numeratorFields, 0, {});
    require(numerator.has_value(), numerator ? "" : numerator.error());
    requireExact(numerator->internalEnergyJoulesPerCubicMeter, 0.60000000000000009, "exact energy density (J/m^3)");

    input.internalEnergyJoules = -1;
    input.components.back().kilograms = 0x1p-53;
    const auto sumFields = assemble();
    require(!world::sampleUniformMaterialField(*sumFields, 0), "rounding of the component sum must use exact fallback");
    const auto sum = world::sampleMaterialField(*sumFields, 0, {});
    require(sum.has_value(), sum ? "" : sum.error());
    requireExact(sum->densityKilogramsPerCubicMeter, std::nextafter(6.0, 7.0), "exact total density (kg/m^3)");

    input.components.resize(1);
    input.internalEnergyJoules = 1e308;
    const auto hotFields = assemble();
    const auto hot = world::sampleMaterialField(*hotFields, 0, {});
    require(!hot && hot.error() == "unrepresentable internal energy density",
            "finite bulk energy with unrepresentable local density must assemble and report unavailable sample");
    requireExact(world::pointProperties(*hotFields, 0).densityKilogramsPerCubicMeter, 6, "hot bulk density (kg/m^3)");
    requireExact(world::pointProperties(*hotFields, 0).velocityMetersPerSecond.coordinateX, 1,
                 "hot bulk velocity (m/s)");
}

void checkUniformUnderflow() {
    // All quotients tested here are below half the smallest subnormal binary64.
    const std::array corners{world::Vector3Double{}, world::Vector3Double{3, 0, 0}, world::Vector3Double{0, 4, 0},
                             world::Vector3Double{0, 0, 2}};
    world::MaterialPointInput input{{corners}, {{component, 1}}, 0, {}};
    constexpr double smallest = std::numeric_limits<double>::denorm_min();
    const auto requireUnavailable = [&](std::string_view quantity) {
        const auto assembled = world::assembleMaterialFields(std::span{&input, 1}, 12);
        require(assembled.has_value(), assembled ? "" : assembled.error());
        const auto ordinary = world::sampleMaterialField(**assembled, 0, {});
        const auto exact = world::sampleExactMaterialField(**assembled, 0, {});
        require(!ordinary && !exact && ordinary.error().find(quantity) != std::string::npos &&
                    ordinary.error() == exact.error(),
                std::format("ordinary and exact homogeneous reads must report unrepresentable {}", quantity));
    };

    input.components.push_back({component + 1, smallest});
    requireUnavailable("component density");
    input.components.pop_back();
    input.internalEnergyJoules = -smallest;
    requireUnavailable("internal energy density");
    input.internalEnergyJoules = 0;
    input.momentumKilogramMetersPerSecond.coordinateY = -smallest;
    requireUnavailable("momentum density");
    const auto representable = world::assembleMaterialFields(std::span{&input, 1}, 13);
    require(representable.has_value(), representable ? "" : representable.error());
    requireExact(world::pointProperties(**representable, 0).velocityMetersPerSecond.coordinateY, -smallest,
                 "smallest nonzero bulk velocity");
    input.components.front().kilograms = 4;
    const auto unrepresentable = world::assembleMaterialFields(std::span{&input, 1}, 14);
    require(!unrepresentable && unrepresentable.error() == "point 0: unrepresentable point velocity",
            "a nonzero integrated momentum cannot underflow to a zero aggregate velocity");
}

} // namespace

void checkUniformFieldValidation() {
    checkUniformPaths();
    checkUniformUnderflow();
    std::puts("uniform field validation | verified fast path, two exact fallbacks, finite bulk with unavailable local "
              "energy density, and representable and unrepresentable subnormal velocities");
}
} // namespace derivean::engine::test::spatialAccuracy
