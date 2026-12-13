#pragma once

#include "fault-survey/fn/FaultDepth.hpp"
#include "fault-survey/schema/FaultSurvey.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-fracture/fn/FaultProjection.hpp"
#include "world-fracture/fn/FaultSection.hpp"
#include "world-frame/fn/Transform.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdint>
#include <utility>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeFaultTrace(const FaultTrace& trace, world::Vector3Double pointMeters,
                                                       double depthMeters, double surfaceHeightMeters) {
    const double depthBelowSurfaceMeters = depthMeters + surfaceHeightMeters;
    const world::FaultSection section{.frame = trace.frame,
                                      .lengthMeters = trace.lengthMeters,
                                      .depthMeters = trace.depthMeters,
                                      .openingMeters = trace.openingMeters,
                                      .strikeSlipMeters = trace.strikeSlipMeters,
                                      .verticalSlipMeters = trace.verticalSlipMeters};
    const auto tangentPoint = world::faultTangentPointMeters(section, pointMeters, depthBelowSurfaceMeters);
    const auto geometry = world::faultGeometry(section);
    if (!geometry || !tangentPoint) {
        return nullptr;
    }
    const auto clearance = world::faultClearance(section, *tangentPoint);
    const auto firstDirections = world::faultWallTopDirections(section.frame, geometry->first);
    const auto secondDirections = world::faultWallTopDirections(section.frame, geometry->second);
    const auto& clock = trace.firstFailure;
    if (!firstDirections || !secondDirections || !clearance || !time::isFiniteSimulationClock(clock) ||
        !std::isfinite(trace.accumulatedSlipMeters) || !std::isfinite(trace.normalStressPascals) ||
        !std::isfinite(trace.strikeStressPascals) || !std::isfinite(trace.verticalStressPascals)) {
        return nullptr;
    }
    const auto topEdge = [](const world::FaultWall& wall) {
        return nlohmann::json{describeCoordinates(wall.topStartMeters), describeCoordinates(wall.topEndMeters)};
    };
    const auto topDirections = [](const auto& directions) {
        return nlohmann::json{describeCoordinates(directions[0]), describeCoordinates(directions[1])};
    };
    // Top vertices retain their planar material coordinates. The rays follow local relief.
    return {{"markerIndex", trace.markerIndex},
            {"cellIndex", trace.cellIndex},
            {"firstFailure", {{"epochSeconds", clock.epochSeconds}, {"localSeconds", clock.localSeconds}}},
            {"originMeters", describeCoordinates(trace.frame.originMeters)},
            {"axes", describeColumns(trace.frame.axes)},
            {"firstWallTopMeters", topEdge(geometry->first)},
            {"secondWallTopMeters", topEdge(geometry->second)},
            {"firstWallTopDirections", topDirections(*firstDirections)},
            {"secondWallTopDirections", topDirections(*secondDirections)},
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
            {"atDepth", intersectsFaultDepth(trace, depthMeters, surfaceHeightMeters)},
            {"insideOpening", clearance->insideOpening},
            {"signedPlaneDistanceMeters", world::localPosition(section.frame, *tangentPoint).coordinateX}};
}

// Index membership covers the cell footprint. Only the exact probe point can be inside an opening.
// An unavailable local index must never masquerade as an intact column.
[[nodiscard]] inline nlohmann::json describeFaults(const FaultSurvey& survey, std::uint32_t totalCellCount,
                                                   std::uint32_t cellIndex, world::Vector3Double pointMeters,
                                                   double depthMeters, double surfaceHeightMeters) {
    const double depthBelowSurfaceMeters = depthMeters + surfaceHeightMeters;
    if (survey.tracesByCell.size() != totalCellCount || cellIndex >= totalCellCount ||
        !std::isfinite(depthBelowSurfaceMeters) || !std::isnormal(world::computeVectorLengthSquared(pointMeters))) {
        return nullptr;
    }
    auto traces = nlohmann::json::array();
    for (const auto index : survey.tracesByCell[cellIndex]) {
        if (index >= survey.traces.size() || survey.traces[index].cellIndex >= totalCellCount) {
            return nullptr;
        }
        auto reading = describeFaultTrace(survey.traces[index], pointMeters, depthMeters, surfaceHeightMeters);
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
