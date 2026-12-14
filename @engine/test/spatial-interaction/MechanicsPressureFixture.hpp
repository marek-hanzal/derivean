#pragma once

#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <vector>

namespace derivean::engine::test::interaction {
inline constexpr world::SpaceBox pressureRegion{{1, 0, -2}, {5, 3, 2}};
inline constexpr int pressurePascals = 100;
inline constexpr double pressureFixtureGapMeters = 1.0 / 64;

struct PressureBodyReference {
    double faceAreaSquareMeters;
    double densityKilogramsPerCubicMeter;
    world::Vector3Double faceCentroidMeters;
    double side;
};

struct PressureFixture {
    world::MatterView initial;
    std::vector<PressureBodyReference> bodies;
    double gapMeters;
    double tangentVelocityXMetersPerSecond;
};

PressureFixture makePressureFixture(bool split, double gapMeters, double tangentVelocityXMetersPerSecond = 0);
double pressureKineticJoules(const PressureBodyReference& body, double arealImpulse);
void checkPressureBalance(const PressureFixture& fixture, const world::MatterView& view, double arealImpulse,
                          const char* stage);
} // namespace derivean::engine::test::interaction
