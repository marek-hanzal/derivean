#pragma once
#include "Observation.hpp"
#include "RadialCheck.hpp"

namespace derivean::engine::test::motionReference {
[[nodiscard]] std::vector<double> checkDistribution(
    const world::MatterView& initial, const Profile& reference, const Observation& observation,
    std::span<const simulation::thermodynamics::ThermodynamicState> states);
} // namespace derivean::engine::test::motionReference
