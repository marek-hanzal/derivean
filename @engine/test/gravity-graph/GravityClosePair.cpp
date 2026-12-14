#include "GravityCycle.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cstdio>

namespace derivean::engine::test::gravityControl {
namespace {
// The independent separation integral for the 1 m legs is derived in docs/gravity-graph.md.
void checkInteraction(const simulation::gravity::GravityMechanics& mechanics) {
    const auto& masses = mechanics.field->massesKilograms;
    const auto& lower = mechanics.volumes.at(0);
    const auto& upper = mechanics.volumes.at(1);
    constexpr double legMeters = 1;
    const double scaleJoules = simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                               masses.at(0) * masses.at(1) / legMeters;
    const double forceNewtons = 18.40304656027 * scaleJoules / legMeters;
    const double mutualJoules = -4.89357160637 * scaleJoules;
    const double actualJoules = mechanics.potentialEnergyJoules - lower.selfEnergyJoules - upper.selfEnergyJoules;
    constexpr double tolerance = 1e-4;
    compare(actualJoules, mutualJoules, "0.2 mm gap mutual energy J", -tolerance * mutualJoules);
    compare(lower.forceNewtons.coordinateX, 0, "0.2 mm gap force X N", tolerance * forceNewtons);
    compare(lower.forceNewtons.coordinateY, 0, "0.2 mm gap force Y N", tolerance * forceNewtons);
    compare(lower.forceNewtons.coordinateZ, forceNewtons, "0.2 mm gap force Z N", tolerance * forceNewtons);
    require(lower.forceNewtons == scaleVector(upper.forceNewtons, -1), "0.2 mm gap force imbalance");
}
} // namespace

void checkClosePair() {
    auto points = spheres::ironSpheres(spheres::Configuration::alongX);
    points.resize(2);
    for (std::size_t index = 0; index < points.size(); ++index) {
        auto& point = points[index];
        const double originalVolume = materialVolumeCubicMeters(point.extent);
        const double faceMeters = index == 0 ? -0.0001 : 0.0001;
        const double apexMeters = index == 0 ? -0.0021 : 0.0021;
        point.extent.cornersMeters = {
            world::Vector3Double{1, 0, faceMeters}, {2, 0, faceMeters}, {1, 1, faceMeters}, {1, 0, apexMeters}};
        const double fraction = materialVolumeCubicMeters(point.extent) / originalVolume;
        point.components.front().kilograms *= fraction;
        point.internalEnergyJoules *= fraction;
    }
    const auto target = frame(checked(world::makeMatterView(points, 2, spheres::sphereLayout())));
    const auto expected = checked(gravityMechanics(target.field));
    checkInteraction(expected);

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
            require(after.potentialEnergyJoules < before.potentialEnergyJoules &&
                        moved.reading.potentialJoulesPerKilogram < original.reading.potentialJoulesPerKilogram,
                    "closing the gap did not increase binding and change the remote potential");
            compareReading(checked(gravityAt(original.field, spheres::probeMeters)), original.reading);
            std::printf("S05 | 0.2 mm gap, %s, workers %u, lower force Z %.12g N, gravity %.12g to %.12g J\n",
                        mode == clock::TimeMode::DeepTime ? "Deep Time" : "Day Time", workers, received.coordinateZ,
                        before.potentialEnergyJoules, after.potentialEnergyJoules);
        }
    }
}
} // namespace derivean::engine::test::gravityControl
