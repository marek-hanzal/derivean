#pragma once
#include "RadialCheck.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

namespace derivean::engine::test::motionReference {
// Follow-up to the 170 GPa rejection. Keep the primary preselected S09f probe separate.
inline constexpr Vector3Double innerPositionMeters{-959691, -366569, 0};

struct Compression {
    double gravityPerSquareSecond{};
    std::vector<double> pressureWeights;
};

[[nodiscard]] Compression compareCompression(const world::MatterView& initial, const RadialSolution& solution,
                                             std::span<const simulation::thermodynamics::ThermodynamicState> states,
                                             std::span<const double> spherePressurePascals);
} // namespace derivean::engine::test::motionReference
