#include "RotationReading.hpp"

#include "SpatialReadingFixtures.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <format>
#include <limits>
#include <numeric>
#include <string_view>
#include <vector>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using namespace fixtures;
using Coordinate = double world::Vector3Double::*;
constexpr std::array<Coordinate, 3> coordinates{&world::Vector3Double::coordinateX, &world::Vector3Double::coordinateY,
                                                &world::Vector3Double::coordinateZ};
constexpr world::SpaceBox wholeBox{{-2, -1, -0.5}, {2, 1, 0.5}};
constexpr world::SpaceBox leftHalf{wholeBox.lowerMeters, {0, 1, 0.5}};
constexpr world::SpaceBox rightHalf{{0, -1, -0.5}, wholeBox.upperMeters};
constexpr world::SpaceBox narrowBox{{1, 0.25, 0.125}, {1 + 0x1p-18, 0.5, 0.375}};
constexpr double densityKilogramsPerCubicMeter = 3;
constexpr double angularSpeedRadiansPerSecond = 2;
constexpr double relativeBalanceTolerance = 1e-10;
constexpr double tetrahedronCubicMeters = 8.0 / 6;
constexpr double momentumSlope = densityKilogramsPerCubicMeter * angularSpeedRadiansPerSecond;

struct RotationFrame {
    world::Vector3Double originMeters;
    bool cycleAxes;

    world::Vector3Double orient(world::Vector3Double local) const {
        return cycleAxes ? world::Vector3Double{local.coordinateZ, local.coordinateX, local.coordinateY} : local;
    }

    world::Vector3Double toPlanet(world::Vector3Double local) const {
        return world::addVectors(originMeters, orient(local));
    }

    world::SpaceBox toPlanetBox(world::SpaceBox local) const {
        return {toPlanet(local.lowerMeters), toPlanet(local.upperMeters)};
    }
};

struct BoxReference {
    double cubicMeters;
    double massKilograms;
    double internalEnergyJoules;
    world::Vector3Double momentum;
    world::Vector3Double absoluteMomentum;
    world::Vector3Double angularMomentum;
    world::Vector3Double absoluteAngularMomentum;
    double kineticEnergyJoules;
};

double meanSquare(double lower, double upper) {
    const double center = std::midpoint(lower, upper);
    const double width = upper - lower;
    return center * center + width * width / 12;
}

double meanAbsolute(double lower, double upper) {
    if (lower >= 0 || upper <= 0) {
        return std::abs(std::midpoint(lower, upper));
    }
    return (lower * lower + upper * upper) / (2 * (upper - lower));
}

BoxReference integrateRectangle(world::SpaceBox box, double angularOriginZMeters = 0) {
    const auto& lower = box.lowerMeters;
    const auto& upper = box.upperMeters;
    const auto width = world::subtractVectors(upper, lower);
    const double volume = width.coordinateX * width.coordinateY * width.coordinateZ;
    const double mass = densityKilogramsPerCubicMeter * volume;
    const double centerX = std::midpoint(lower.coordinateX, upper.coordinateX);
    const double centerY = std::midpoint(lower.coordinateY, upper.coordinateY);
    const double centerZ = std::midpoint(lower.coordinateZ, upper.coordinateZ) - angularOriginZMeters;
    const double meanAbsoluteX = meanAbsolute(lower.coordinateX, upper.coordinateX);
    const double meanAbsoluteY = meanAbsolute(lower.coordinateY, upper.coordinateY);
    const double meanAbsoluteZ =
        meanAbsolute(lower.coordinateZ - angularOriginZMeters, upper.coordinateZ - angularOriginZMeters);
    const double axialInertia =
        mass * (meanSquare(lower.coordinateX, upper.coordinateX) + meanSquare(lower.coordinateY, upper.coordinateY));
    const double massTimesAngularSpeed = mass * angularSpeedRadiansPerSecond;
    const double axialAngularMomentum = angularSpeedRadiansPerSecond * axialInertia;
    return {
        volume,
        mass,
        volume * (-10 + 2 * centerX),
        {-massTimesAngularSpeed * centerY, massTimesAngularSpeed * centerX, 0},
        {massTimesAngularSpeed * meanAbsoluteY, massTimesAngularSpeed * meanAbsoluteX, 0},
        {-massTimesAngularSpeed * centerX * centerZ, -massTimesAngularSpeed * centerY * centerZ, axialAngularMomentum},
        {massTimesAngularSpeed * meanAbsoluteX * meanAbsoluteZ, massTimesAngularSpeed * meanAbsoluteY * meanAbsoluteZ,
         axialAngularMomentum},
        0.5 * angularSpeedRadiansPerSecond * axialAngularMomentum};
}

world::MatterView assembleRotation(RotationFrame frame) {
    std::vector<world::MaterialPointInput> inputs;
    appendBox(inputs, wholeBox, [&](const world::MaterialVolume& local) {
        world::Vector3Double centroid{};
        world::MaterialVolume planetExtent{};
        for (std::size_t corner = 0; corner < local.cornersMeters.size(); ++corner) {
            centroid = world::addVectors(centroid, world::scaleVector(local.cornersMeters[corner], 0.25));
            planetExtent.cornersMeters[corner] = frame.toPlanet(local.cornersMeters[corner]);
        }
        // Centroid densities are simplex averages. Store the corresponding conserved totals.
        const auto momentumDensity =
            frame.orient({-momentumSlope * centroid.coordinateY, momentumSlope * centroid.coordinateX, 0});
        world::MaterialPointInput input{planetExtent,
                                        {{1, densityKilogramsPerCubicMeter * tetrahedronCubicMeters}},
                                        (-10 + 2 * centroid.coordinateX) * tetrahedronCubicMeters,
                                        world::scaleVector(momentumDensity, tetrahedronCubicMeters)};
        using Quantity = world::MaterialFieldQuantity;
        input.fieldGradients = {
            {Quantity::internalEnergy, 0, frame.orient({2, 0, 0})},
            {frame.cycleAxes ? Quantity::momentumY : Quantity::momentumX, 0, frame.orient({0, -momentumSlope, 0})},
            {frame.cycleAxes ? Quantity::momentumZ : Quantity::momentumY, 0, frame.orient({momentumSlope, 0, 0})}};
        return input;
    });
    const auto layout = frame.toPlanetBox({{-3, -2, -1}, {3, 2, 1}});
    return checked(world::makeMatterView(inputs, 505, {layout, 0.5, 4096}), "commit affine rotation");
}

void compareVector(world::Vector3Double actual, world::Vector3Double expected, world::Vector3Double tolerance,
                   std::string_view quantity) {
    for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
        compare(actual.*coordinates[axis], expected.*coordinates[axis], tolerance.*coordinates[axis],
                std::format("{} [{}]", quantity, "XYZ"[axis]));
    }
}

// Each coordinate uses three interior nodes at the center and ±3/4 of the half-width. Their weights are
// 11/27 and 8/27 for each outer node. This reproduces the mean of 1, x, x^2 and x^3 on the interval.
std::array<double, 3> quadratureNodes(double lower, double upper) {
    const double center = std::midpoint(lower, upper);
    const double displacement = (upper - lower) * 0.375;
    return {center - displacement, center, center + displacement};
}

double kineticEnergyFromSamples(const world::MatterView& view, RotationFrame frame, world::SpaceBox box,
                                double volume) {
    const auto sampleX = quadratureNodes(box.lowerMeters.coordinateX, box.upperMeters.coordinateX);
    const auto sampleY = quadratureNodes(box.lowerMeters.coordinateY, box.upperMeters.coordinateY);
    const auto sampleZ = quadratureNodes(box.lowerMeters.coordinateZ, box.upperMeters.coordinateZ);
    constexpr std::array weights{8.0 / 27, 11.0 / 27, 8.0 / 27};
    double mean = 0;
    for (std::size_t plane = 0; plane < weights.size(); ++plane) {
        for (std::size_t row = 0; row < weights.size(); ++row) {
            for (std::size_t column = 0; column < weights.size(); ++column) {
                const auto position = frame.toPlanet({sampleX[column], sampleY[row], sampleZ[plane]});
                const auto point = checked(world::readPosition(view, position), "resolved kinetic energy quadrature");
                require(point.sample && point.sample->velocityMetersPerSecond,
                        "rotation quadrature fell outside matter");
                const auto& sample = *point.sample;
                mean += weights[column] * weights[row] * weights[plane] * 0.5 * sample.densityKilogramsPerCubicMeter *
                        world::computeVectorLengthSquared(*sample.velocityMetersPerSecond);
            }
        }
    }
    return mean * volume;
}

void checkRotationCrop(const world::MatterView& view, RotationFrame frame, world::SpaceBox box, const char* name) {
    const auto reference = integrateRectangle(box);
    const auto actual = checked(world::readVolume(view, frame.toPlanetBox(box), frame.originMeters), name);
    require(actual.fields == view->fields && actual.angularMomentum, "rotation crop omitted requested moments");
    require(actual.angularMomentum->originMeters.coordinateX == frame.originMeters.coordinateX &&
                actual.angularMomentum->originMeters.coordinateY == frame.originMeters.coordinateY &&
                actual.angularMomentum->originMeters.coordinateZ == frame.originMeters.coordinateZ,
            "angular integral returned the wrong reference origin");
    compare(actual.occupiedCubicMeters, reference.cubicMeters, 1e-10 * reference.cubicMeters, "rotation crop (m^3)");
    compare(world::totalMassKilograms(actual), reference.massKilograms, 1e-10 * reference.massKilograms, "mass (kg)");
    compare(actual.internalEnergyJoules, reference.internalEnergyJoules,
            1e-10 * std::abs(reference.internalEnergyJoules), "signed internal energy (J)");
    compareVector(actual.momentumKilogramMetersPerSecond, frame.orient(reference.momentum),
                  frame.orient(world::scaleVector(reference.absoluteMomentum, relativeBalanceTolerance)),
                  "linear momentum (kg m/s)");
    compareVector(actual.angularMomentum->kilogramMetersSquaredPerSecond, frame.orient(reference.angularMomentum),
                  frame.orient(world::scaleVector(reference.absoluteAngularMomentum, relativeBalanceTolerance)),
                  "angular momentum (kg m^2/s)");
    const double kinetic = kineticEnergyFromSamples(view, frame, box, reference.cubicMeters);
    compare(kinetic, reference.kineticEnergyJoules, 1e-10 * reference.kineticEnergyJoules,
            "resolved kinetic energy (J)");
    const auto momentum = actual.angularMomentum->kilogramMetersSquaredPerSecond;
    std::printf("rotation %s | %.15g kg, angular momentum (%.15g, %.15g, %.15g) kg m^2/s, kinetic %.15g J\n", name,
                world::totalMassKilograms(actual), momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ,
                kinetic);
}

void checkRotationFrame(RotationFrame frame, const char* name) {
    const auto view = assembleRotation(frame);
    for (double coordinate : {-1.0, 1.0}) {
        const auto point =
            checked(world::readPosition(view, frame.toPlanet({coordinate, 0, 0})), "rotation speed probe");
        require(point.sample && point.sample->velocityMetersPerSecond && point.fields == view->fields,
                "rotation probe has no velocity or wrong source");
        compareVector(*point.sample->velocityMetersPerSecond, frame.orient({0, 2 * coordinate, 0}),
                      frame.orient({0, 2e-10, 0}), "rotation speed (m/s)");
    }
    std::printf("rotation frame %s | local probes (±1, 0, 0) m read (0, ±2, 0) m/s\n", name);
    checkRotationCrop(view, frame, wholeBox, "whole");
    checkRotationCrop(view, frame, leftHalf, "negative half");
    checkRotationCrop(view, frame, rightHalf, "positive half");
    checkRotationCrop(view, frame, narrowBox, "small off-axis crop");

    constexpr double originOffsetZMeters = 1;
    const auto alternativeOrigin = frame.toPlanet({0, 0, originOffsetZMeters});
    const auto reference = integrateRectangle(rightHalf, originOffsetZMeters);
    const auto offset =
        checked(world::readVolume(view, frame.toPlanetBox(rightHalf), alternativeOrigin), "offset angular origin");
    require(offset.angularMomentum.has_value(), "offset angular origin was lost");
    compareVector(offset.angularMomentum->kilogramMetersSquaredPerSecond, frame.orient(reference.angularMomentum),
                  frame.orient(world::scaleVector(reference.absoluteAngularMomentum, relativeBalanceTolerance)),
                  "angular momentum about origin one metre above the rotation center (kg m^2/s)");
    require(!world::readVolume(view, frame.toPlanetBox(wholeBox), {0, std::numeric_limits<double>::infinity(), 0}),
            "angular momentum accepted a non-finite origin");
}
} // namespace

bool checkSpatialRotationReading() try {
    checkRotationFrame({{}, false}, "local");
    checkRotationFrame({{6371000, -2352000, 1590000}, false}, "translated");
    checkRotationFrame({{6371000, -2352000, 1590000}, true}, "translated, local Z mapped to planet X");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09d rotation production reads failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
