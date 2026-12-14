#pragma once
#include "Study.hpp"
#include "planet-motion/schema/MotionReport.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test::planetReference {
struct Projection {
    std::vector<double> pressurePascals;
    std::vector<double> temperatureKelvin;
    std::vector<double> ironMassFraction;
    std::vector<Vector3Double> gravityNewtons;
    std::vector<Vector3Double> residualNewtons;
    std::vector<double> surfaceRadiiMeters;
};

[[nodiscard]] std::vector<double> measureRadii(const world::MatterView& matter, std::span<const OccupiedShell> shells);
[[nodiscard]] Projection compareProjection(const world::MatterView& reference, const GravityMechanics& referenceGravity,
                                           std::span<const OccupiedShell> shells, const world::MatterView& matter,
                                           std::span<const ThermodynamicState> material,
                                           const simulation::motion::MotionReport& motion);
void describeDifferences(std::string_view pair, const Projection& first, const Projection& second,
                         std::span<const Vector3Double> firstField, std::span<const Vector3Double> secondField);
} // namespace derivean::engine::test::planetReference
