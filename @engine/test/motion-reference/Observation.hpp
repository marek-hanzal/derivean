#pragma once
#include "Site.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

namespace derivean::engine::test::motionReference {
// One dual test function for the momentum of the material volume containing the probe.
struct Observation {
    std::size_t point;
    double kilograms;
    std::vector<std::array<double, 4>> weights;
    std::vector<Vector3Double> pressureAreasSquareMeters;
};

[[nodiscard]] Observation observeFunctional(const world::MaterialFields& fields, std::size_t point,
                                            const std::array<double, 4>& coefficients);
[[nodiscard]] Observation observe(const world::MatterView& matter, Vector3Double position);
[[nodiscard]] Observation observeOpposite(const world::MatterView& matter);
[[nodiscard]] Vector3Double pressureForceNewtons(
    const Observation& observation, std::span<const simulation::thermodynamics::ThermodynamicState> states);
} // namespace derivean::engine::test::motionReference
