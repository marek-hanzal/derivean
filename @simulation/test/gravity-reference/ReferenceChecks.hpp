#pragma once

#include "SimulationTestSupport.hpp"
#include "gravity-reference/DirectGravity.hpp"
#include <format>
#include <limits>

namespace derivean::simulation::test::gravityReference {

inline double directionErrorRadians(Vector3Double first, Vector3Double second) {
    // All eight probes have a nonzero reference. A missing direction must fail even at the weakest probe.
    if (!(computeVectorLength(first) > 0 && computeVectorLength(second) > 0)) {
        return std::numeric_limits<double>::infinity();
    }
    return std::atan2(computeVectorLength(computeCrossProduct(first, second)), computeDotProduct(first, second));
}

inline void checkVector(int& failures, const std::string& inputs, Vector3Double actual, Vector3Double expected,
                        double tolerance, const char* unit) {
    requireSimulationNear(failures, (inputs + " X").c_str(), actual.coordinateX, expected.coordinateX, tolerance, unit);
    requireSimulationNear(failures, (inputs + " Y").c_str(), actual.coordinateY, expected.coordinateY, tolerance, unit);
    requireSimulationNear(failures, (inputs + " Z").c_str(), actual.coordinateZ, expected.coordinateZ, tolerance, unit);
    requireSimulationNear(failures, (inputs + " error norm").c_str(),
                          computeVectorLength(subtractVectors(actual, expected)), 0, tolerance, unit);
}

inline constexpr int routineOrder = 14;

void checkReference(int& failures, const DirectGravity& reference, const world::MaterialFields& fields);

} // namespace derivean::simulation::test::gravityReference
