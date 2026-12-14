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

gravity::GravityInteraction measure(const ContactGeometry& geometry, bool reverse, bool rotate) {
    const auto [lowerHeight, upperHeight, shift, skew, side, gap] = geometry;
    const auto volume = [&](double offset, double face, double height) {
        world::MaterialVolume result{{Vector3Double{1 + offset, 0, face},
                                      {2 + offset, 0, face},
                                      {1 + offset + skew, side, face},
                                      {1 + offset, 0, face + height}}};
        if (rotate) {
            for (auto& vertex : result.cornersMeters) {
                const auto [first, second, third] = vertex;
                vertex = {(first + 2 * second + 2 * third) / 3, (2 * first + second - 2 * third) / 3,
                          (-2 * first + 2 * second - third) / 3};
            }
        }
        return result;
    };
    std::vector<world::MaterialPointInput> points{{volume(0, -gap / 2, -lowerHeight), {{1, 2}}, 0, {}},
                                                  {volume(shift, gap / 2, upperHeight), {{1, 3}}, 0, {}}};
    if (reverse) {
        std::swap(points[0], points[1]);
    }
    const auto inventory = world::makeMatterView(points, 9, {{{-4, -4, -4}, {4, 4, 4}}, 2, 512});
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

void checkContact(int& failures, const ContactGeometry& geometry) {
    const auto coarse = contactReference(geometry, 10);
    const auto reference = contactReference(geometry, 12);
    const auto description = std::format("2 and 3 kg, heights {} and {} m, gap {} m, shift {} m", geometry.lowerHeight,
                                         geometry.upperHeight, geometry.gap, geometry.shift);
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
    const Vector3Double offset{geometry.shift, 0, geometry.gap + (geometry.lowerHeight + geometry.upperHeight) / 4};
    const auto couples = addVectors(direct.firstTorqueNewtonMeters, direct.secondTorqueNewtonMeters);
    const auto orbital = computeCrossProduct(offset, direct.forceOnFirstNewtons);
    requireSimulationNear(failures, (description + " total torque").c_str(),
                          computeVectorLength(subtractVectors(couples, orbital)), 0, 1e-13 * force, "N m");
}
} // namespace

void checkGravityContact(int& failures) {
    checkContact(failures, {.002, .002, 0, 0, 1, .0002});
    checkContact(failures, {.001, .0015, .12, .25, .8, .0002});
}
} // namespace derivean::simulation::test::gravityInteraction
