#include "SimulationTestSupport.hpp"
#include "gravity-interaction/TranslatedPair.hpp"
#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include <algorithm>
#include <format>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
namespace gravityInteraction {
void checkGravityQuadrature(int& failures);
void checkGravityRange(int& failures);
void checkGravityContact(int& failures);

namespace {
using world::MaterialVolume;
using world::Vector3Double;

gravity::GravityView sources(const std::vector<std::pair<MaterialVolume, double>>& bodies) {
    std::vector<world::MaterialPointInput> points;
    points.reserve(bodies.size());
    for (const auto& [volume, mass] : bodies) {
        points.push_back({volume, {{1, mass}}, 0, {}});
    }
    const auto fields = world::assembleMaterialFields(points, 1);
    if (!fields) {
        throw std::runtime_error(fields.error());
    }
    auto field = gravity::assembleGravityField(*fields);
    if (!field) {
        throw std::runtime_error(field.error());
    }
    return *field;
}

gravity::GravityMechanics evaluate(int& failures, const std::vector<std::pair<MaterialVolume, double>>& bodies) {
    const auto field = sources(bodies);
    auto result = gravity::gravityMechanics(field);
    if (!result) {
        throw std::runtime_error(result.error());
    }
    requireSimulationCondition(failures, result->field == field && result->volumes.size() == bodies.size(),
                               "Gravity preserves the input field and source count");
    return std::move(*result);
}

void checkPair(int& failures, Vector3Double translation) {
    auto other = skew;
    for (auto& vertex : other.cornersMeters) {
        vertex = addVectors(vertex, translation);
    }
    const auto description = std::format("20 and 50 tonnes, translation ({}, {}, {}) m", translation.coordinateX,
                                         translation.coordinateY, translation.coordinateZ);
    const auto check = [&](const char* quantity, double actual, double expected, double tolerance, const char* unit) {
        requireSimulationNear(failures, std::format("{} {}", description, quantity).c_str(), actual, expected,
                              tolerance, unit);
    };
    const auto compare = [&](const char* quantity, Vector3Double actual, Vector3Double expected, double tolerance,
                             const char* unit) {
        check(std::format("{} X", quantity).c_str(), actual.coordinateX, expected.coordinateX, tolerance, unit);
        check(std::format("{} Y", quantity).c_str(), actual.coordinateY, expected.coordinateY, tolerance, unit);
        check(std::format("{} Z", quantity).c_str(), actual.coordinateZ, expected.coordinateZ, tolerance, unit);
    };
    const auto coarse = translatedPair(translation, 12);
    const auto reference = translatedPair(translation, 24);
    const double forceScale = computeVectorLength(reference.forceNewtons);
    const double energyScale = -reference.mutualEnergyJoules;
    check("reference self energy", coarse.selfEnergyJoules, reference.selfEnergyJoules, 3e-9, "J");
    check("reference mutual energy", coarse.mutualEnergyJoules, reference.mutualEnergyJoules, 1e-5 * energyScale, "J");
    compare("reference force", coarse.forceNewtons, reference.forceNewtons, 1e-5 * forceScale, "N");
    compare("reference first torque", coarse.firstTorqueNewtonMeters, reference.firstTorqueNewtonMeters,
            2e-6 * forceScale, "N m");
    compare("reference second torque", coarse.secondTorqueNewtonMeters, reference.secondTorqueNewtonMeters,
            2e-6 * forceScale, "N m");

    const auto result = evaluate(failures, {{skew, firstKilograms}, {other, secondKilograms}});
    const auto& first = result.volumes[0];
    const auto& second = result.volumes[1];
    check("first self energy", first.selfEnergyJoules, reference.selfEnergyJoules, 3e-9, "J");
    check("mutual energy", result.potentialEnergyJoules - first.selfEnergyJoules - second.selfEnergyJoules,
          reference.mutualEnergyJoules, 1e-4 * energyScale, "J");
    compare("force", first.forceNewtons, reference.forceNewtons, 1e-4 * forceScale, "N");
    compare("first torque", first.torqueAboutCentroidNewtonMeters, reference.firstTorqueNewtonMeters, 1e-4 * forceScale,
            "N m");
    compare("second torque", second.torqueAboutCentroidNewtonMeters, reference.secondTorqueNewtonMeters,
            1e-4 * forceScale, "N m");
    compare("mass-weighted acceleration", first.meanAccelerationMetersPerSecondSquared,
            scaleVector(reference.forceNewtons, 1 / firstKilograms), 1e-4 * forceScale / firstKilograms, "m/s^2");
    const auto orbital = computeCrossProduct(translation, second.forceNewtons);
    requireSimulationCondition(failures, computeVectorLength(orbital) > 0.001 * forceScale,
                               "Centroid forces alone miss a resolvable moment");
    compare("force balance", addVectors(first.forceNewtons, second.forceNewtons), {}, 1e-15 * forceScale, "N");
    compare(
        "torque balance",
        addVectors(orbital, addVectors(first.torqueAboutCentroidNewtonMeters, second.torqueAboutCentroidNewtonMeters)),
        {}, 1e-13 * forceScale, "N m");

    for (const int exponent : {-300, -263, 300}) {
        const double factor = std::ldexp(1.0, exponent);
        const auto scaled = evaluate(failures, {{skew, firstKilograms * factor}, {other, secondKilograms * factor}});
        const auto inputs = std::format("mass factor 2^{} removed from", exponent);
        const double inverseSquare = 1 / (factor * factor);
        compare((inputs + " force").c_str(), scaleVector(scaled.volumes[0].forceNewtons, inverseSquare),
                first.forceNewtons, 1e-13 * forceScale, "N");
        compare((inputs + " torque").c_str(),
                scaleVector(scaled.volumes[0].torqueAboutCentroidNewtonMeters, inverseSquare),
                first.torqueAboutCentroidNewtonMeters, 1e-13 * forceScale, "N m");
        check((inputs + " energy").c_str(), scaled.potentialEnergyJoules * inverseSquare, result.potentialEnergyJoules,
              1e-14, "J");
    }

    const auto reverse = evaluate(failures, {{other, secondKilograms}, {skew, firstKilograms}});
    check("exchanged energy", reverse.potentialEnergyJoules, result.potentialEnergyJoules, 1e-14, "J");
    for (std::size_t index = 0; index < 2; ++index) {
        const auto& original = result.volumes[index];
        const auto& exchanged = reverse.volumes[1 - index];
        compare("exchanged force", original.forceNewtons, exchanged.forceNewtons, 1e-13 * forceScale, "N");
        compare("exchanged torque", original.torqueAboutCentroidNewtonMeters, exchanged.torqueAboutCentroidNewtonMeters,
                1e-13 * forceScale, "N m");
    }
}

void checkPartition(int& failures) {
    const auto parent = evaluate(failures, {{skew, firstKilograms}});
    const auto& isolated = parent.volumes.front();
    requireSimulationCondition(failures,
                               isolated.forceNewtons == Vector3Double{} &&
                                   isolated.torqueAboutCentroidNewtonMeters == Vector3Double{} &&
                                   isolated.meanAccelerationMetersPerSecondSquared == Vector3Double{} &&
                                   isolated.selfEnergyJoules == parent.potentialEnergyJoules,
                               "One skew tetrahedron has binding energy without a resultant or couple");
    const auto middle = scaleVector(addVectors(skew.cornersMeters[1], skew.cornersMeters[2]), 0.5);
    auto first = skew;
    auto second = skew;
    first.cornersMeters[1] = middle;
    second.cornersMeters[2] = middle;
    const auto children = evaluate(failures, {{first, firstKilograms / 2}, {second, firstKilograms / 2}});
    requireSimulationNear(failures, "20 tonne tetrahedron bisected at edge 1-2, total energy",
                          children.potentialEnergyJoules, isolated.selfEnergyJoules, -2e-4 * isolated.selfEnergyJoules,
                          "J");
}

void checkOrientation(int& failures, bool transposedEdge) {
    const auto turn = [](Vector3Double point) {
        return Vector3Double{-point.coordinateX, -point.coordinateY, point.coordinateZ};
    };
    auto other = skew;
    if (transposedEdge) {
        std::swap(other.cornersMeters[0], other.cornersMeters[1]);
        for (auto index : {2, 3}) {
            other.cornersMeters[index] = scaleVector(other.cornersMeters[index], -1);
        }
    } else {
        for (auto& vertex : other.cornersMeters) {
            vertex = addVectors(vertex, {1, 0.875, 0.125});
        }
    }
    const auto original = evaluate(failures, {{skew, firstKilograms}, {other, secondKilograms}});
    const auto reverse = evaluate(failures, {{other, secondKilograms}, {skew, firstKilograms}});
    auto rotated = skew;
    for (auto* volume : {&rotated, &other}) {
        for (auto& vertex : volume->cornersMeters) {
            vertex = turn(vertex);
        }
    }
    const auto turned = evaluate(failures, {{rotated, firstKilograms}, {other, secondKilograms}});
    requireSimulationNear(failures, "20 and 50 tonnes after exact half-turn about Z, energy",
                          turned.potentialEnergyJoules, original.potentialEnergyJoules, 1e-15, "J");
    for (std::size_t index = 0; index < 2; ++index) {
        const auto& before = original.volumes[index];
        const auto& after = turned.volumes[index];
        const auto& exchanged = reverse.volumes[1 - index];
        requireSimulationNear(failures, "Exchanged orientation, intrinsic torque change",
                              computeVectorLength(subtractVectors(before.torqueAboutCentroidNewtonMeters,
                                                                  exchanged.torqueAboutCentroidNewtonMeters)),
                              0, 1e-15, "N m");
        requireSimulationNear(failures, "Exchanged orientation, force change",
                              computeVectorLength(subtractVectors(before.forceNewtons, exchanged.forceNewtons)), 0,
                              1e-15, "N");
        requireSimulationNear(failures, "Half-turn about Z, self energy", after.selfEnergyJoules,
                              before.selfEnergyJoules, 1e-15, "J");
        requireSimulationNear(failures, "Half-turn about Z, force change",
                              computeVectorLength(subtractVectors(turn(before.forceNewtons), after.forceNewtons)), 0,
                              1e-15, "N");
        requireSimulationNear(failures, "Half-turn about Z, intrinsic torque change",
                              computeVectorLength(subtractVectors(turn(before.torqueAboutCentroidNewtonMeters),
                                                                  after.torqueAboutCentroidNewtonMeters)),
                              0, 1e-15, "N m");
    }
}

void checkRefinement(int& failures) {
    for (const double heightMeters : {0.01, 0.001}) {
        MaterialVolume first{{Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0.2, 0.3, heightMeters}}};
        auto second = first;
        for (auto& vertex : second.cornersMeters) {
            vertex.coordinateZ -= 1.01 * heightMeters;
        }
        const auto result = evaluate(failures, {{first, firstKilograms}, {second, secondKilograms}});
        const double scale = 6.67430e-11 * firstKilograms * secondKilograms;
        const auto inputs =
            std::format("translated sheets {} m thick, gap {} m, vertical force", heightMeters, 0.01 * heightMeters);
        // Finer surface and depth evaluation (docs/gravity-contact.md).
        const double expected = heightMeters == 0.01 ? -17.66728876 : -18.72549740;
        requireSimulationNear(failures, inputs.c_str(), result.volumes[0].forceNewtons.coordinateZ, expected * scale,
                              -1e-4 * expected * scale, "N");
    }
}

void checkCube(int& failures) {
    constexpr double massKilograms = 60'000;
    constexpr Vector3Double directions[]{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    std::array<unsigned, 3> order{0, 1, 2};
    std::vector<std::pair<MaterialVolume, double>> parts;
    do {
        const auto first = directions[order[0]];
        const auto second = addVectors(first, directions[order[1]]);
        parts.push_back({MaterialVolume{{Vector3Double{}, first, second, {1, 1, 1}}}, massKilograms / 6});
    } while (std::ranges::next_permutation(order).found);
    const auto cube = evaluate(failures, parts);
    // Signed bracket of equation 32 in Seidov and Skvirsky (docs/credits.md), unit side length.
    const double coefficient = (2 * std::sqrt(3.0) - std::sqrt(2.0) - 1) / 5 + std::numbers::pi / 3 +
                               std::log((std::sqrt(2.0) - 1) * (2 - std::sqrt(3.0)));
    const double expected = coefficient * 6.67430e-11 * massKilograms * massKilograms;
    requireSimulationNear(failures, "1 m cube of six tetrahedra, 60000 kg, signed energy", cube.potentialEnergyJoules,
                          expected, -1e-4 * expected, "J");
}
} // namespace
} // namespace gravityInteraction

int runGravityInteractionTests() {
    using namespace gravityInteraction;
    int failures = 0;
    checkGravityQuadrature(failures);
    checkGravityRange(failures);
    checkGravityContact(failures);
    checkPair(failures, {1, 0.875, 0.125});
    checkPair(failures, skew.cornersMeters[1]);
    checkPair(failures, {8, 7, 1});
    checkPartition(failures);
    checkCube(failures);
    checkOrientation(failures, false);
    checkOrientation(failures, true);
    checkRefinement(failures);
    return failures;
}
} // namespace derivean::simulation::test
