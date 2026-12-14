#pragma once

namespace derivean::simulation::test::initialReference {
// With x² = 1 - p/centralPressure the first two fields have finite, nonzero limits at the origin.
struct Reduced {
    double radiusOverCoordinateMeters;
    double massOverCoordinateCubedKilograms;
    double internalEnergyJoules{};
    double gravitationalEnergyJoules{};
};
} // namespace derivean::simulation::test::initialReference
