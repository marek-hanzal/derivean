#include "fault-history/fn/FaultHistory.hpp"

#include "fault-response/fn/FaultResponse.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

bool equalVector(world::Vector3Double first, world::Vector3Double second) {
    return first.coordinateX == second.coordinateX && first.coordinateY == second.coordinateY &&
           first.coordinateZ == second.coordinateZ;
}

bool sameMarker(const FaultMarker& first, const FaultMarker& second) {
    return equalVector(first.direction, second.direction) && equalVector(first.normal, second.normal) &&
           first.response == second.response &&
           time::areSimulationClocksEqual(first.firstFailure, second.firstFailure) &&
           first.lengthMeters == second.lengthMeters && first.depthMeters == second.depthMeters &&
           first.accumulatedSlipMeters == second.accumulatedSlipMeters &&
           first.tensileFailure == second.tensileFailure && first.shearFailure == second.shearFailure;
}

bool validMarker(const FaultMarker& marker, const world::WorldGrid& grid, time::SimulationClock clock) {
    using namespace world;
    if (computeVectorLengthSquared(marker.direction) == 0.) {
        return sameMarker(marker, {});
    }
    const auto& response = marker.response;
    constexpr double tolerance = 64. * std::numeric_limits<double>::epsilon();
    if (!(std::abs(computeVectorLengthSquared(marker.direction) - 1.) <= tolerance &&
          std::abs(computeVectorLengthSquared(marker.normal) - 1.) <= tolerance &&
          std::abs(computeDotProduct(marker.direction, marker.normal)) <= tolerance && marker.lengthMeters > 0. &&
          marker.lengthMeters <= 2. * grid.planetRadiusMeters && time::isFiniteSimulationClock(marker.firstFailure) &&
          validFaultResponse(response))) {
        return false;
    }
    if (!response.fractured) {
        return time::areSimulationClocksEqual(marker.firstFailure, {}) && marker.accumulatedSlipMeters == 0. &&
               marker.depthMeters == 0. && !marker.tensileFailure && !marker.shearFailure;
    }
    return (marker.tensileFailure || marker.shearFailure) && marker.depthMeters > 0. &&
           marker.depthMeters <= marker.lengthMeters && std::isfinite(marker.accumulatedSlipMeters) &&
           marker.accumulatedSlipMeters >= 0. &&
           marker.accumulatedSlipMeters + tolerance * marker.lengthMeters >=
               std::hypot(response.strikeSlipMeters, response.verticalSlipMeters) &&
           time::compareSimulationClocks(marker.firstFailure, {}) >= 0 &&
           time::compareSimulationClocks(marker.firstFailure, clock) <= 0;
}

} // namespace

bool validFaultState(const FaultState& state, const world::WorldGrid& grid, time::SimulationClock clock) {
    return state.markers.size() == grid.totalCellCount && std::ranges::all_of(state.markers, [&](const auto& marker) {
               return time::areSimulationClocksEqual(clock, {}) ? sameMarker(marker, {})
                                                                : validMarker(marker, grid, clock);
           });
}

bool sameFaultState(const FaultState& first, const FaultState& second) {
    return std::ranges::equal(first.markers, second.markers, sameMarker);
}

bool beginFaultHistory(FaultWorkspace& workspace, const world::WorldGrid& grid, const MantleFlow* previous,
                       time::SimulationClock start) {
    if (!previous) {
        if (!time::areSimulationClocksEqual(start, {})) {
            return false;
        }
        workspace.state.markers.assign(grid.totalCellCount, {});
        return true;
    }
    // A request inside an already sampled interval replaces its whole
    // tentative response, including its initial orientation and first break.
    const auto& source =
        time::areSimulationClocksEqual(start, previous->start) ? previous->openingFaults : previous->faults;
    if (!source || !validFaultState(*source, grid, start)) {
        return false;
    }
    workspace.state = *source;
    return true;
}

} // namespace derivean::simulation::planet
