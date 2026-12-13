#pragma once

#include "time/schema/SimulationClock.hpp"
#include "world-frame/schema/MaterialFrame.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// Derived from a material marker. The trace runs along frame.axes[1] through
// frame.originMeters in planet coordinates. Axis 0 points from wall one to
// wall two, axis 2 points up. Slip is the motion of the second wall relative to the first.
struct FaultTrace {
    std::uint32_t markerIndex{};
    std::uint32_t cellIndex{};
    time::SimulationClock firstFailure{};
    world::MaterialFrame frame{};
    double lengthMeters{};
    double depthMeters{};
    double openingMeters{};
    double strikeSlipMeters{};
    double verticalSlipMeters{};
    double accumulatedSlipMeters{};
    double normalStressPascals{};
    double strikeStressPascals{};
    double verticalStressPascals{};
    bool tensileFailure{};
    bool shearFailure{};
};

} // namespace derivean::simulation::planet
