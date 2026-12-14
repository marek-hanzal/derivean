#include "SimulationTestSupport.hpp"
#include "gravity-graph/fn/GravityGraph.hpp"
#include "gravity-interaction/ContactReference.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <format>
#include <stdexcept>

namespace derivean::simulation::test::gravityInteraction {
namespace {
using world::Vector3Double;

gravity::GravityInteraction integratePair(std::vector<world::MaterialPointInput> points, bool reverse, bool rotate) {
    if (reverse) {
        std::swap(points[0], points[1]);
    }
    if (rotate) {
        for (auto& point : points) {
            for (auto& vertex : point.extent.cornersMeters) {
                const auto [first, second, third] = vertex;
                vertex = {(first + 2 * second + 2 * third) / 3, (2 * first + second - 2 * third) / 3,
                          (-2 * first + 2 * second - third) / 3};
            }
        }
    }
    const auto inventory = world::makeMatterView(points, 9, {{{-200, -200, -200}, {200, 200, 200}}, 100, 512});
    if (!inventory) {
        throw std::runtime_error(inventory.error());
    }
    const auto field = gravity::assembleGravityField((*inventory)->fields);
    if (!field) {
        throw std::runtime_error(field.error());
    }
    const auto [system, decision] = gravity::binding::integrate({(*inventory)->fields}, {*field});
    if (!system.value) {
        throw std::runtime_error(decision.value.reason);
    }
    const auto& first = system.value->volumes[reverse ? 1 : 0];
    const auto& second = system.value->volumes[reverse ? 0 : 1];
    if (first.forceNewtons != scaleVector(second.forceNewtons, -1)) {
        throw std::runtime_error("Mismatched thin-volume force and reaction");
    }
    const auto original = [&](Vector3Double vector) {
        if (!rotate) {
            return vector;
        }
        const auto [firstComponent, secondComponent, thirdComponent] = vector;
        return Vector3Double{(firstComponent + 2 * secondComponent - 2 * thirdComponent) / 3,
                             (2 * firstComponent + secondComponent + 2 * thirdComponent) / 3,
                             (2 * firstComponent - 2 * secondComponent - thirdComponent) / 3};
    };
    return {system.value->potentialEnergyJoules - first.selfEnergyJoules - second.selfEnergyJoules,
            original(first.forceNewtons), original(first.torqueAboutCentroidNewtonMeters),
            original(second.torqueAboutCentroidNewtonMeters)};
}

gravity::GravityInteraction measure(const ContactGeometry& geometry, bool reverse, bool rotate) {
    const auto [lowerHeight, upperHeight, shift, skew, side, gap, bevelSlope] = geometry;
    const auto volume = [&](double offset, double face, double height) {
        return world::MaterialVolume{{Vector3Double{1 + offset, 0, face},
                                      {2 + offset, 0, face},
                                      {1 + offset + skew, side, face},
                                      {1 + offset + bevelSlope * std::abs(height), 0, face + height}}};
    };
    std::vector<world::MaterialPointInput> points{{volume(0, -gap / 2, -lowerHeight), {{1, 2}}, 0, {}},
                                                  {volume(shift, gap / 2, upperHeight), {{1, 3}}, 0, {}}};
    return integratePair(std::move(points), reverse, rotate);
}

void checkDifferentSizes(int& failures, double side, const gravity::GravityInteraction& expected,
                         double largerAllowance, double smallerAllowance) {
    // Independent integration of the large plate's columns, see docs/gravity-contact.md.
    const world::MaterialVolume lower{
        {Vector3Double{1, 0, -0.0025}, {101, 0, -0.0025}, {1, 100, -0.0025}, {1, 0, -1.0025}}};
    const world::MaterialVolume upper{
        {Vector3Double{1, 0, 0.0025}, {1 + side, 0, 0.0025}, {1, side, 0.0025}, {1, 0, 0.0025 + side / 100}}};
    for (const auto& [reverse, rotate] : {std::pair{false, false}, std::pair{true, false}, std::pair{false, true}}) {
        const auto result = integratePair({{lower, {{1, 2}}, 0, {}}, {upper, {{1, 3}}, 0, {}}}, reverse, rotate);
        const auto inputs =
            std::format("2 and 3 kg, 100 m and {} m sides, 5 mm gap, exchanged {}, rotated {}", side, reverse, rotate);
        requireSimulationNear(failures, inputs.c_str(), result.energyJoules, expected.energyJoules, 1.5e-17, "J");
        const auto compare = [&](const char* quantity, Vector3Double value, Vector3Double reference, double tolerance,
                                 const char* unit) {
            requireSimulationNear(failures, std::format("{} {} vector difference", inputs, quantity).c_str(),
                                  computeVectorLength(subtractVectors(value, reference)), 0, tolerance, unit);
        };
        compare("force", result.forceOnFirstNewtons, expected.forceOnFirstNewtons, 1.5e-18, "N");
        compare("larger torque", result.firstTorqueNewtonMeters, expected.firstTorqueNewtonMeters, largerAllowance,
                "N m");
        compare("smaller torque", result.secondTorqueNewtonMeters, expected.secondTorqueNewtonMeters, smallerAllowance,
                "N m");
    }
}

void checkContact(int& failures, const ContactGeometry& geometry) {
    const auto coarse = contactReference(geometry, 10);
    const auto reference = contactReference(geometry, 12);
    const auto description =
        std::format("2 and 3 kg, heights {} and {} m, gap {} m, shift {} m, bevel slope {}", geometry.lowerHeight,
                    geometry.upperHeight, geometry.gap, geometry.shift, geometry.bevelSlope);
    const double scale = 6.67430e-11 * 2 * 3;
    const double force = computeVectorLength(reference.forceOnFirstNewtons) * scale;
    const auto check = [&](const char* label, const gravity::GravityInteraction& actual, double multiplier,
                           const gravity::GravityInteraction& target, double targetScale, double allowance) {
        const auto inputs = std::format("{} {}", description, label);
        requireSimulationNear(failures, inputs.c_str(), actual.energyJoules * multiplier,
                              target.energyJoules * targetScale, -allowance * target.energyJoules * targetScale, "J");
        const auto compare = [&](const char* quantity, Vector3Double value, Vector3Double expected, const char* unit) {
            const auto component = [&](const char* axis, double observed, double wanted) {
                requireSimulationNear(failures, std::format("{} {} {}", inputs, quantity, axis).c_str(),
                                      observed * multiplier, wanted * targetScale, allowance * force, unit);
            };
            component("X", value.coordinateX, expected.coordinateX);
            component("Y", value.coordinateY, expected.coordinateY);
            component("Z", value.coordinateZ, expected.coordinateZ);
        };
        compare("force", actual.forceOnFirstNewtons, target.forceOnFirstNewtons, "N");
        compare("first torque", actual.firstTorqueNewtonMeters, target.firstTorqueNewtonMeters, "N m");
        compare("second torque", actual.secondTorqueNewtonMeters, target.secondTorqueNewtonMeters, "N m");
    };
    check("reference orders 10 and 12", coarse, scale, reference, scale, 2e-5);
    const auto direct = measure(geometry, false, false);
    check("direct", direct, 1, reference, scale, 1e-4);
    check("exchanged", measure(geometry, true, false), 1, direct, 1, 1e-13);
    check("oblique", measure(geometry, false, true), 1, direct, 1, 1e-11);
    const Vector3Double offset{geometry.shift + geometry.bevelSlope * (geometry.upperHeight - geometry.lowerHeight) / 4,
                               0, geometry.gap + (geometry.lowerHeight + geometry.upperHeight) / 4};
    const auto couples = addVectors(direct.firstTorqueNewtonMeters, direct.secondTorqueNewtonMeters);
    const auto orbital = computeCrossProduct(offset, direct.forceOnFirstNewtons);
    requireSimulationNear(failures, (description + " total torque").c_str(),
                          computeVectorLength(subtractVectors(couples, orbital)), 0, 1e-13 * force, "N m");
}
} // namespace

void checkGravityContact(int& failures) {
    checkContact(failures, {.002, .002, 0, 0, 1, .0002});
    checkContact(failures, {.001, .0015, .12, .25, .8, .0002});
    checkContact(failures, {.002, .002, 0, 0, 1, .0002, 1});
    checkDifferentSizes(failures, 0.01,
                        {-1.47986825368e-11,
                         {-9.7474553885e-13, -9.7474553885e-13, 3.641591273e-13},
                         {-8.854480103e-12, 8.854480103e-12, 0},
                         {-3.20041742e-18, 3.20041742e-18, 0}},
                        1.3e-17, 5e-23);
    checkDifferentSizes(failures, 1,
                        {-1.5271086101e-11,
                         {-1.0047000141e-12, -1.0047000141e-12, 6.643836099e-13},
                         {-1.6173941184e-11, 1.6173941184e-11, 0},
                         {-1.084290728e-14, 1.084290728e-14, 0}},
                        5e-17, 2e-19);
    checkDifferentSizes(failures, 0.8,
                        {-1.5178276901e-11,
                         {-1.0070489098e-12, -1.0070489098e-12, 6.242401598e-13},
                         {-1.5214522165e-11, 1.5214522165e-11, 0},
                         {-7.82222890e-15, 7.82222890e-15, 0}},
                        5e-17, 2e-19);
    checkDifferentSizes(failures, 1.2,
                        {-1.5362366398e-11,
                         {-1.0010450252e-12, -1.0010450252e-12, 6.996461591e-13},
                         {-1.7008976466e-11, 1.7008976466e-11, 0},
                         {-1.401404703e-14, 1.401404703e-14, 0}},
                        5e-17, 2e-19);
}
} // namespace derivean::simulation::test::gravityInteraction
