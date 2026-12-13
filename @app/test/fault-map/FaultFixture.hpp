#pragma once

#include "SupportMapFixture.hpp"
#include "fault-survey/schema/FaultSurvey.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::application::test {

inline world::Vector3Double tracePosition(const simulation::planet::FaultTrace& trace, double fraction) {
    return addVectors(trace.frame.originMeters, scaleVector(trace.frame.axes[1], 0.5 * trace.lengthMeters * fraction));
}

inline void appendTestTrace(simulation::planet::FaultSurvey& survey, const world::WorldGrid& grid,
                            world::Vector3Double up, world::Vector3Double strike, double opening, double slip,
                            double depth) {
    up = normalizeVector(up);
    strike = normalizeVector(projectOntoTangentPlane(strike, up));
    const auto index = static_cast<std::uint32_t>(survey.traces.size());
    const auto& trace = survey.traces.emplace_back(simulation::planet::FaultTrace{
        .markerIndex = index + 703U,
        .cellIndex = locateSurfaceCell(grid, up),
        .frame = {scaleVector(up, grid.planetRadiusMeters), {computeCrossProduct(strike, up), strike, up}},
        .lengthMeters = grid.planetRadiusMeters * 0.24,
        .depthMeters = depth,
        .openingMeters = opening,
        .strikeSlipMeters = -slip,
        .verticalSlipMeters = 0.75 * slip,
        .accumulatedSlipMeters = 1.25 * slip,
        .tensileFailure = opening > 0. || slip == 0.,
        .shearFailure = slip > 0.,
    });
    // These short arcs cross a few known cells. Sample the physical segment
    // including the exact seam and both endpoints, independently of the shader.
    for (int step = -256; step <= 256; ++step) {
        auto& list = survey.tracesByCell.at(locateSurfaceCell(grid, tracePosition(trace, step / 256.)));
        if (list.empty() || list.back() != index) {
            list.push_back(index);
        }
    }
}

inline simulation::planet::PlanetState faultFixture() {
    auto planet = smallMapFixture().value();
    auto materials = std::make_shared<simulation::planet::PlanetMaterials>(*planet.materials);
    auto survey = std::make_shared<simulation::planet::FaultSurvey>();
    const auto& grid = *planet.grid;
    survey->tracesByCell.resize(grid.totalCellCount);
    // Two perpendicular traces at the +X/+Z seam, followed by a meridian
    // across the north pole and a closed tensile scar crossing the date line.
    appendTestTrace(*survey, grid, {1, 0.08, 1}, {1, 0, -1}, 5., 0., 250.);
    appendTestTrace(*survey, grid, {1, 0.08, 1}, {0, 1, 0}, 0., 4., 880.);
    appendTestTrace(*survey, grid, {0, 1, 0}, {1, 0, 1}, 1.5, 4., 750.);
    appendTestTrace(*survey, grid, {-1, 0.2, 0}, {0, 0, 1}, 0., 0., 32.);
    // A diagonal grazing a pole sharply changes projected direction.
    appendTestTrace(*survey, grid, {-0.03, -1, 0.02}, {1, 0, 1}, 5., 0., 16.);
    materials->faultSurvey = std::move(survey);
    planet.materials = std::move(materials);
    return planet;
}

} // namespace derivean::application::test
