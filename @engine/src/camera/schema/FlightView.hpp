#pragma once
#include "camera/schema/FlightHorizon.hpp"
#include "camera/schema/FlightViewport.hpp"
#include "planet-run/schema/Revision.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <optional>

namespace derivean::engine::camera {
// Publish with the matching geometry. Subtract originMeters in double before narrowing positions.
struct FlightView {
    planetRun::Revision revision;
    world::Vector3Double eyeMeters;
    world::Vector3Double originMeters;
    world::Vector3Double forward;
    world::Vector3Double right;
    world::Vector3Double up;
    world::Vector3Double outward;
    double tangentHalfVertical;
    double nearMeters;
    double farMeters;
    FlightViewport viewport;
    double speedMetersPerSecond = 1;
    double pitchRadians = 0;
    // Restore the exact transported heading on map return without inverting the displayed rotation.
    std::optional<FlightHorizon> horizon{};
    world::Vector3Double radialRight{};
    bool preferLocalHorizon = false;

    bool operator==(const FlightView&) const = default;
};
} // namespace derivean::engine::camera
