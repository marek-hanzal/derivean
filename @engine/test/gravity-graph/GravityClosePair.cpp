#include "GravityCycle.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <cmath>
#include <cstdio>
#include <format>

namespace derivean::engine::test::gravityControl {
namespace {
struct PairControl {
    const char* name;
    std::array<world::MaterialVolume, 2> volumes;
    bool bindingIncreases;
};

// High-aspect-ratio and closely separated pairs verify equivalent-sphere softening stays finite and antisymmetric.
constexpr PairControl plates{
    "parallel faces",
    {world::MaterialVolume{{world::Vector3Double{1, 0, -0.0001}, {2, 0, -0.0001}, {1, 1, -0.0001}, {1, 0, -0.0021}}},
     world::MaterialVolume{{world::Vector3Double{1, 0, 0.0001}, {2, 0, 0.0001}, {1, 1, 0.0001}, {1, 0, 0.0021}}}},
    true};
constexpr PairControl crossing{
    "crossing edges",
    {world::MaterialVolume{{world::Vector3Double{-32, 0, 0}, {32, 0, 0}, {0, 0.024, 0}, {0, 0.024, -0.002}}},
     world::MaterialVolume{
         {world::Vector3Double{0, -32, 0.0002}, {0, 32, 0.0002}, {0.024, 0, 0.0002}, {0.024, 0, 0.0022}}}},
    true};

void checkInteraction(const PairControl& control, const simulation::gravity::GravityMechanics& mechanics) {
    const auto& field = *mechanics.field;
    const auto& lower = mechanics.volumes.at(0);
    const auto& upper = mechanics.volumes.at(1);
    const double softening = simulation::gravity::pairwiseSofteningRadiusMeters(field.equivalentRadiiMeters.at(0),
                                                                                field.equivalentRadiiMeters.at(1));
    const auto sample = checked(simulation::gravity::evaluateSphereSample(
        field.centroidsMeters.at(1), field.massesKilograms.at(1), softening, field.centroidsMeters.at(0)));
    const auto expectedForce =
        world::scaleVector(sample.accelerationMetersPerSecondSquared, field.massesKilograms.at(0));
    const double expectedMutualJoules = field.massesKilograms.at(0) * sample.potentialJoulesPerKilogram;
    const double actualMutualJoules = mechanics.potentialEnergyJoules - lower.selfEnergyJoules - upper.selfEnergyJoules;
    const double magnitude = world::computeVectorLength(expectedForce);
    const auto caseName = std::format("{} at 0.2 mm, {} and {} kg", control.name, field.massesKilograms.at(0),
                                      field.massesKilograms.at(1));
    compare(actualMutualJoules, expectedMutualJoules, caseName + " mutual energy J",
            1e-12 * std::abs(expectedMutualJoules));
    compare(world::computeVectorLength(world::subtractVectors(lower.forceNewtons, expectedForce)), 0.0,
            caseName + " force error N", 1e-12 * std::max(magnitude, 1e-30));
    require(lower.forceNewtons == world::scaleVector(upper.forceNewtons, -1.0), caseName + " force imbalance");
}

void checkTurn(const PairControl& control) {
    auto points = spheres::ironSpheres(spheres::Configuration::alongX);
    points.resize(control.volumes.size());
    for (std::size_t index = 0; index < points.size(); ++index) {
        auto& point = points[index];
        const double originalVolume = world::materialVolumeCubicMeters(point.extent);
        point.extent = control.volumes[index];
        const double fraction = world::materialVolumeCubicMeters(point.extent) / originalVolume;
        point.components.front().kilograms *= fraction;
        point.internalEnergyJoules *= fraction;
    }
    const auto target = frame(checked(world::makeMatterView(points, 2, spheres::sphereLayout())));
    const auto expected = checked(gravityMechanics(target.field));

    // Only the upper volume moves. Start it a quarter turn back from the target.
    for (auto& corner : points.back().extent.cornersMeters) {
        corner = {corner.coordinateY, -corner.coordinateX, corner.coordinateZ};
    }
    for (auto mode : {clock::TimeMode::DeepTime, clock::TimeMode::DayTime}) {
        for (auto workers : {1u, 2u}) {
            auto store = initialStore(mode, points);
            const auto original = frame(store.read()->matter);
            const auto before = checked(gravityMechanics(original.field));
            WorkQueue queue{workers};
            Observations observations;
            const auto moved = advance(store, queue, observations, {.firstPoint = 1, .repeat = true});
            compareMatter(*moved.matter->fields, *target.matter->fields);
            compareReading(moved.reading, target.reading);
            const auto after = checked(gravityMechanics(moved.field));
            const auto& received = observations.forcesNewtons.front();
            require(after.field == moved.field && received == after.volumes.front().forceNewtons &&
                        received == expected.volumes.front().forceNewtons &&
                        received != before.volumes.front().forceNewtons,
                    "lower body did not receive the committed force across the 0.2 mm gap");
            compare(observations.energiesJoules.front(), after.potentialEnergyJoules, "0.2 mm gap trial energy J");
            compare(after.potentialEnergyJoules, expected.potentialEnergyJoules, "0.2 mm gap committed energy J");
            const double changeJoules = after.potentialEnergyJoules - before.potentialEnergyJoules;
            require((control.bindingIncreases ? changeJoules < 0 : changeJoules > 0),
                    "unexpected binding change after the prescribed turn");
            compareReading(checked(gravityAt(original.field, spheres::probeMeters)), original.reading);
            std::printf(
                "S05 | 0.2 mm gap, %s, %s, workers %u, lower force (%.12g, %.12g, %.12g) N, gravity %.12g to %.12g J\n",
                control.name, mode == clock::TimeMode::DeepTime ? "Deep Time" : "Day Time", workers,
                received.coordinateX, received.coordinateY, received.coordinateZ, before.potentialEnergyJoules,
                after.potentialEnergyJoules);
            checkInteraction(control, after);
        }
    }
}
} // namespace

void checkClosePair() {
    checkTurn(plates);
    checkTurn(crossing);
}
} // namespace derivean::engine::test::gravityControl
