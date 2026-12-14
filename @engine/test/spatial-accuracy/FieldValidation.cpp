#include "FieldValidation.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-range/schema/RangeRequest.hpp"
#include "matter-range/schema/StrictExceedance.hpp"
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
#include <utility>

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

    const auto exactOrigin = world::exactMaterialFieldPosition(origin);
    auto exactPosition = exactOrigin;
    exactPosition[2] += world::ExactMaterialFieldNumber{1, 3};
    const auto exactSample = world::sampleExactMaterialField(fields, 0, exactPosition);
    require(exactSample.has_value(), exactSample ? "" : exactSample.error());
    requireExact(exactSample->densityKilogramsPerCubicMeter, 2.0 / 3.0, "exact trace at z=1/3 m (kg/m^3)");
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

void checkUniformPointRangeAgreement(const world::MaterialVolume& extent, world::Vector3Double probe,
                                     double expectedDensity, double expectedLegacy) {
    const world::MaterialPointInput input{extent, {{component, 1}}, 0, {}};
    world::MatterView current;
    const auto committed = simulation::commitMatter(current, std::span{&input, 1}, layout);
    require(committed.has_value(), committed ? "" : committed.error());

    const auto reading = world::readPosition(current, probe);
    require(reading && reading->sample && reading->material, "expected homogeneous sample and aggregate at the probe");
    const auto enclosure = world::readRange(current, {probe, probe});
    require(enclosure && enclosure->minimum && enclosure->maximum, "expected a certified range at the probe");

    const double sampled = reading->sample->densityKilogramsPerCubicMeter;
    const double upper = enclosure->maximum->upper;
    require(sampled >= enclosure->minimum->lower && sampled <= upper,
            std::format("homogeneous point density {:.17g} kg/m^3 exceeds its certified enclosure "
                        "[{:.17g}, {:.17g}] kg/m^3",
                        sampled, enclosure->minimum->lower, upper));
    const auto threshold = world::readRange(current, {probe, probe}, world::RangeRequest{.strictThreshold = upper});
    require(threshold && threshold->strictExceedance == world::StrictExceedance::no,
            "a strict threshold at the enclosing upper endpoint must prove no");
    requireExact(sampled, expectedDensity, "correctly rounded homogeneous density (kg/m^3)");
    require(expectedLegacy == 0 || reading->material->densityKilogramsPerCubicMeter == expectedLegacy,
            "legacy aggregate no longer reports the S01 density");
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
    checkUniformPointRangeAgreement({{{{}, {0.1, 0, 0}, {0, 0.1, 0}, {0, 0, 0.7}}}}, {0.01, 0.01, 0.1},
                                    857.14285714285711, 857.14285714285722);
    // Perturbation 2^-15 nearly cancels the two products in the determinant. Permuting
    // corners can alter the S01 aggregate by dozens of kg/m^3 without changing its support.
    world::MaterialVolume thin{{{{}, {1, 1 + 0x1p-15, 0}, {1 - 0x1p-15 + 0x1p-52, 1, 0}, {0, 0, 1}}}};
    const world::Vector3Double thinProbe{(1 + thin.cornersMeters[2].coordinateX) / 4, (2 + 0x1p-15) / 4, 0.25};
    checkUniformPointRangeAgreement(thin, thinProbe, 6442452480.047241, 0);
    std::swap(thin.cornersMeters[1], thin.cornersMeters[2]);
    checkUniformPointRangeAgreement(thin, thinProbe, 6442452480.047241, 0);
    checkRejections();
    std::printf("affine field validation | 2 kg/m^3, -4 J/m^3 and 2 m/s at z=1 m and after translation by 2^52 m "
                "per axis, four homogeneous underflows rejected, three certified density checks\n");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "affine field validation: %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
