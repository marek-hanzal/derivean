#include "FieldValidation.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter/fn/CommitMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <format>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using world::MaterialFieldQuantity;
constexpr std::uint32_t component = 17;
constexpr world::SpatialLayout layout{{{-2, -2, -2}, {5, 5, 5}}, 1, 200};

world::MaterialPointInput ramp(world::Vector3Double origin = {}) {
    // Volume is exactly 1/2 m^3. With z measured from origin, prescribe 2z kg/m^3,
    // -4z J/m^3 and a velocity of 2 m/s along Y wherever the density is positive.
    const std::array corners{
        origin,
        world::Vector3Double{origin.coordinateX + 1, origin.coordinateY, origin.coordinateZ},
        world::Vector3Double{origin.coordinateX, origin.coordinateY + 1, origin.coordinateZ},
        world::Vector3Double{origin.coordinateX, origin.coordinateY, origin.coordinateZ + 3},
    };
    return {{corners},
            {{component, 0.75}},
            -1.5,
            {0, 1.5, 0},
            {{MaterialFieldQuantity::momentumY, 0, {0, 0, 4}},
             {MaterialFieldQuantity::internalEnergy, 0, {0, 0, -4}},
             {MaterialFieldQuantity::componentMass, component, {0, 0, 2}}}};
}

void require(bool passed, std::string_view failure) {
    if (!passed) {
        throw std::runtime_error(std::format("{}", failure));
    }
}

void requireExact(double actual, double expected, std::string_view quantity) {
    require(actual == expected, std::format("{}: actual {:.17g}, expected {:.17g}", quantity, actual, expected));
}

void checkRamp(world::Vector3Double origin) {
    const auto input = ramp(origin);
    const auto assembled = world::assembleMaterialFields(std::span{&input, 1}, 9);
    require(assembled.has_value(), assembled ? "" : assembled.error());
    const auto& fields = **assembled;
    const auto gradients = world::pointFieldGradients(fields, 0);
    require(world::hasMaterialFieldGradients(fields) && gradients.size() == 3, "ramp must retain three gradients");
    require(gradients.front().quantity == MaterialFieldQuantity::componentMass &&
                gradients.front().component == component,
            "ramp gradients must use canonical quantity and component order");
    requireExact(world::pointComponents(fields, 0).front().kilograms, 0.75, "committed mass (kg)");
    requireExact(fields.internalEnergyJoules.front(), -1.5, "committed signed internal energy (J)");
    requireExact(fields.momentumKilogramMetersPerSecond.front().coordinateY, 1.5, "committed Y momentum (kg m/s)");

    const auto boundary = world::sampleMaterialField(fields, 0, origin);
    require(boundary.has_value(), boundary ? "" : boundary.error());
    requireExact(boundary->densityKilogramsPerCubicMeter, 0, "boundary density (kg/m^3)");
    require(!boundary->velocityMetersPerSecond, "the zero-density face must have no velocity");
    const auto side =
        world::sampleMaterialField(fields, 0, {origin.coordinateX, origin.coordinateY, origin.coordinateZ + 1});
    require(side.has_value(), side ? "" : side.error());
    requireExact(side->components.front().kilogramsPerCubicMeter, 2, "component density at z=1 m (kg/m^3)");
    requireExact(side->internalEnergyJoulesPerCubicMeter, -4, "energy density at z=1 m (J/m^3)");
    requireExact(side->momentumKilogramMetersPerSecondPerCubicMeter.coordinateY, 4,
                 "momentum density at z=1 m (kg/(m^2 s))");
    require(side->velocityMetersPerSecond.has_value(), "positive density must have local velocity");
    requireExact(side->velocityMetersPerSecond->coordinateY, 2, "local velocity at z=1 m (m/s)");

    const auto geometry = world::exactMaterialFieldGeometry(input.extent);
    const auto exactOrigin = world::exactMaterialFieldPosition(origin);
    require(geometry.centroidMeters[2] - exactOrigin[2] == world::ExactMaterialFieldNumber{3, 4},
            "local geometric centroid must be at 0.75 m even after translation");
    auto exactPosition = exactOrigin;
    exactPosition[2] += world::ExactMaterialFieldNumber{1, 3};
    const auto exactSample = world::sampleExactMaterialField(fields, 0, exactPosition);
    require(exactSample.has_value(), exactSample ? "" : exactSample.error());
    requireExact(exactSample->densityKilogramsPerCubicMeter, 2.0 / 3.0, "exact trace at z=1/3 m (kg/m^3)");

    // Cross-section area is (1 - z/3)^2 / 2. Its integral through z=1.5 m is 7/16,
    // and integrating z times the same area yields 33/128 m^4. The mass is twice the moment.
    const world::ExactMaterialFieldVector firstMoment{0, 0, world::ExactMaterialFieldNumber{33, 128}};
    require(world::integrateExactMaterialField(0.75, {0, 0, 2}, geometry, {7, 16}, firstMoment, exactOrigin) ==
                world::ExactMaterialFieldNumber{33, 64},
            "mass below z=1.5 m must be exactly 33/64 kg for the affine ramp");
}

void checkSparseStorage() {
    auto uniform = ramp({2, 0, 0});
    uniform.fieldGradients = {{MaterialFieldQuantity::componentMass, component, {}}};
    const std::array input{uniform, ramp()};
    const auto mixed = world::assembleMaterialFields(input, 10);
    require(mixed.has_value(), mixed ? "" : mixed.error());
    const auto& fields = **mixed;
    require(world::pointFieldGradients(fields, 0).empty() && world::pointFieldGradients(fields, 1).size() == 3,
            "the homogeneous point must consume no sparse gradient range");
    const auto assembled = world::assembleMaterialFields(std::span{&uniform, 1}, 11);
    require(assembled.has_value(), assembled ? "" : assembled.error());
    const auto& uniformFields = **assembled;
    require(!world::hasMaterialFieldGradients(uniformFields) && uniformFields.fieldGradients.capacity() == 0 &&
                uniformFields.fieldGradientRanges.capacity() == 0,
            "an all-zero field must allocate no committed gradient buffers");
}

void checkUniformUnderflow() {
    // All quotients tested here are below half the smallest subnormal binary64.
    const std::array corners{world::Vector3Double{}, world::Vector3Double{3, 0, 0}, world::Vector3Double{0, 4, 0},
                             world::Vector3Double{0, 0, 2}};
    world::MaterialPointInput input{{corners}, {{component, 4}}, 0, {}};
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
    input.extent.cornersMeters[3].coordinateZ = 0.25;
    requireUnavailable("material velocity");
}

void checkRejections() {
    const auto initial = ramp();
    world::MatterView current;
    const auto accepted = simulation::commitMatter(current, std::span{&initial, 1}, layout);
    require(accepted.has_value(), accepted ? "" : accepted.error());
    const auto previous = current;
    std::size_t rejections = 0;
    const auto reject = [&](const world::MaterialPointInput& invalid, std::string_view reason) {
        const auto result = simulation::commitMatter(current, std::span{&invalid, 1}, layout);
        require(
            !result && result.error().find(reason) != std::string::npos,
            std::format("expected rejection containing {}. Observed {}", reason, result ? "accepted" : result.error()));
        require(current == previous && current->fields->revision == 1, "rejected update changed the retained snapshot");
        ++rejections;
    };

    auto invalid = initial;
    invalid.components.front().kilograms = std::nextafter(0.75, 0.0);
    reject(invalid, "corner 0: negative affine component density");
    invalid = initial;
    invalid.fieldGradients.back().component = component + 1;
    reject(invalid, "component absent");
    invalid = initial;
    invalid.fieldGradients.push_back(invalid.fieldGradients.back());
    reject(invalid, "duplicate affine field gradient");
    invalid = initial;
    invalid.fieldGradients.front().derivativePerMeter.coordinateX = std::numeric_limits<double>::quiet_NaN();
    reject(invalid, "non-finite affine field gradient");
    invalid = initial;
    invalid.fieldGradients.front().component = component;
    reject(invalid, "default component key");
    invalid = initial;
    invalid.fieldGradients.front().quantity = static_cast<MaterialFieldQuantity>(100);
    reject(invalid, "unknown affine field quantity");
    invalid = initial;
    invalid.internalEnergyJoules = -1;
    reject(invalid, "energy or momentum at zero density");
    invalid = initial;
    invalid.momentumKilogramMetersPerSecond.coordinateY = 2;
    reject(invalid, "energy or momentum at zero density");
    invalid = initial;
    invalid.components.front().kilograms = 0.25;
    invalid.internalEnergyJoules = 0;
    invalid.momentumKilogramMetersPerSecond = {};
    invalid.fieldGradients = {{MaterialFieldQuantity::momentumY, 0, {0, 0, 6e307}}};
    reject(invalid, "unrepresentable affine material velocity");

    std::printf("affine field validation | %zu atomic rejections, including negative density at the first corner "
                "with an integral 1 ulp below 0.75 kg\n",
                rejections);
}
} // namespace

bool checkFieldValidation() try {
    checkRamp({});
    checkRamp({0x1p52, -0x1p52, 0x1p52});
    checkSparseStorage();
    checkUniformUnderflow();
    checkRejections();
    std::printf("affine field validation | 2 kg/m^3, -4 J/m^3, 2 m/s at local z=1 m and exact 33/64 kg below "
                "z=1.5 m, at origin and translated by 2^52 m per axis, four homogeneous underflows rejected\n");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "affine field validation: %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
