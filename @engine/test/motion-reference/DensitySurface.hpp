#pragma once
#include "RadialCheck.hpp"

namespace derivean::engine::test::motionReference {
struct DensitySurface {
    std::array<Vector3Double, 3> corners;
    Vector3Double normal;
    std::array<Vector3Double, 3> tangents;
    double accelerationPerMeter;
    double shellAccelerationPerMeter;
};

[[nodiscard]] std::vector<DensitySurface> densitySurfaces(const world::MaterialFields& fields,
                                                          const RadialSolution& solution);
[[nodiscard]] Vector3Double fieldFromSurfaces(std::span<const DensitySurface> faces, Vector3Double position,
                                              Vector3Double* mean = nullptr);
} // namespace derivean::engine::test::motionReference
