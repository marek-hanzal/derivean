#pragma once
#include "Evolution.hpp"

namespace derivean::engine::test::motionReference {
// Compare initial accelerations, dividing each measured impulse per kg by
// its own duration. A 10 s rest kick supplies no 1 s trajectory.
struct DepthResponse {
    Vector3Double predicted;
    Vector3Double observed;
    Vector3Double refined;
    double uncertainty;
};

[[nodiscard]] DepthResponse measureOpposite(const Prediction& prediction, const MotionResult& coarse,
                                            const MotionResult& fine);
void checkDepthContrast(std::string_view label, const DepthResponse& control, const DepthResponse& first,
                        const DepthResponse& second);
void checkStrength(unsigned seed, const DepthResponse& control, const DepthResponse& full, const DepthResponse& half);
} // namespace derivean::engine::test::motionReference
