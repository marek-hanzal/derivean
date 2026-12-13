#pragma once

#include "fault-survey/schema/FaultSurvey.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-fracture/fn/FaultSection.hpp"
#include "world-frame/fn/Transform.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdint>
#include <utility>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeFaultTrace(const FaultTrace& trace, world::Vector3Double pointMeters,
                                                       double depthBelowSurfaceMeters) {
    const world::FaultSection section{.frame = trace.frame,
                                      .lengthMeters = trace.lengthMeters,
                                      .depthMeters = trace.depthMeters,
                                      .openingMeters = trace.openingMeters,
                                      .strikeSlipMeters = trace.strikeSlipMeters,
                                      .verticalSlipMeters = trace.verticalSlipMeters};
    const auto geometry = world::faultGeometry(section);
    const auto clearance = world::faultClearance(section, pointMeters);
    const auto& clock = trace.firstFailure;
    if (!geometry || !clearance || !time::isFiniteSimulationClock(clock) ||
        !std::isfinite(trace.accumulatedSlipMeters) || !std::isfinite(trace.normalStressPascals) ||
        !std::isfinite(trace.strikeStressPascals) || !std::isfinite(trace.verticalStressPascals)) {
        return nullptr;
    }
    const auto topEdge = [](const world::FaultWall& wall) {
        return nlohmann::json{describeCoordinates(wall.topStartMeters), describeCoordinates(wall.topEndMeters)};
    };
    // A slice follows local relief. Clearance instead tests the Cartesian point against both finite walls.
    return {{"markerIndex", trace.markerIndex},
            {"cellIndex", trace.cellIndex},
            {"firstFailure", {{"epochSeconds", clock.epochSeconds}, {"localSeconds", clock.localSeconds}}},
            {"originMeters", describeCoordinates(trace.frame.originMeters)},
            {"axes", describeColumns(trace.frame.axes)},
            {"firstWallTopMeters", topEdge(geometry->first)},
            {"secondWallTopMeters", topEdge(geometry->second)},
            {"lengthMeters", trace.lengthMeters},
            {"depthMeters", trace.depthMeters},
            {"openingMeters", trace.openingMeters},
            {"strikeSlipMeters", trace.strikeSlipMeters},
            {"verticalSlipMeters", trace.verticalSlipMeters},
            {"accumulatedSlipMeters", trace.accumulatedSlipMeters},
            {"normalStressPascals", trace.normalStressPascals},
            {"strikeStressPascals", trace.strikeStressPascals},
            {"verticalStressPascals", trace.verticalStressPascals},
            {"tensileFailure", trace.tensileFailure},
            {"shearFailure", trace.shearFailure},
            {"atDepth", depthBelowSurfaceMeters >= 0. && depthBelowSurfaceMeters <= trace.depthMeters},
            {"insideOpening", clearance->insideOpening},
            {"signedPlaneDistanceMeters", world::localPosition(section.frame, pointMeters).coordinateX}};
}

// Index membership covers the cell footprint. Only the exact probe point can be inside an opening.
// An unavailable local index must never masquerade as an intact column.
[[nodiscard]] inline nlohmann::json describeFaults(const FaultSurvey& survey, std::uint32_t totalCellCount,
                                                   std::uint32_t cellIndex, world::Vector3Double pointMeters,
                                                   double depthBelowSurfaceMeters) {
    if (survey.tracesByCell.size() != totalCellCount || cellIndex >= totalCellCount) {
        return nullptr;
    }
    auto traces = nlohmann::json::array();
    for (const auto index : survey.tracesByCell[cellIndex]) {
        if (index >= survey.traces.size() || survey.traces[index].cellIndex >= totalCellCount) {
            return nullptr;
        }
        auto reading = describeFaultTrace(survey.traces[index], pointMeters, depthBelowSurfaceMeters);
        if (reading.is_null()) {
            return nullptr;
        }
        traces.push_back(std::move(reading));
    }
    return {{"cellIndex", cellIndex},
            {"pointMeters", describeCoordinates(pointMeters)},
            {"depthBelowSurfaceMeters", depthBelowSurfaceMeters},
            {"traces", std::move(traces)}};
}

} // namespace derivean::simulation::planet
