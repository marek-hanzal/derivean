#pragma once
#include "camera/schema/FlightView.hpp"

namespace derivean::engine::camera {
// A change of physical revision, crop or input speed does not move the observer.
[[nodiscard]] inline bool sameFlightPose(const FlightView& first, const FlightView& second) {
    return first.revision.runIdentity == second.revision.runIdentity && first.eyeMeters == second.eyeMeters &&
           first.forward == second.forward && first.right == second.right;
}
} // namespace derivean::engine::camera
