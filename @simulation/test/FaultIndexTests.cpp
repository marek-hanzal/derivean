#include "SimulationTestSupport.hpp"
#include "fault-probe/fn/DescribeFaults.hpp"
#include "fault-survey/fn/IndexFaults.hpp"
#include "fault-survey/schema/FaultSurvey.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

using planet::FaultSurvey;
using planet::FaultTrace;
using world::Vector3Double;

void appendTrace(const world::WorldGrid& grid, FaultSurvey& survey, Vector3Double radial, Vector3Double course,
                 double lengthMeters) {
    const auto up = world::normalizeVector(radial);
    const auto strike = world::normalizeVector(world::projectOntoTangentPlane(course, up));
    const auto center = world::scaleVector(up, grid.planetRadiusMeters);
    survey.traces.push_back({.markerIndex = static_cast<std::uint32_t>(7 * survey.traces.size() + 3),
                             .cellIndex = world::locateSurfaceCell(grid, center),
                             .frame = {center, {world::computeCrossProduct(strike, up), strike, up}},
                             .lengthMeters = lengthMeters,
                             .depthMeters = 500.,
                             .tensileFailure = true,
                             .shearFailure = true});
}

// Independent spherical test. Check both endpoints against the four great
// circles. Otherwise an edge must meet the plane of the trace between its ends.
// The allowance covers cross products of normalized fixture directions.
bool meetsPolygon(const FaultTrace& trace, const std::array<Vector3Double, 4>& corners) {
    constexpr double tolerance = 64. * std::numeric_limits<double>::epsilon();
    const auto [normal, strike, up] = trace.frame.axes;
    const auto halfLength = trace.lengthMeters * 0.5 / world::computeVectorLength(trace.frame.originMeters);
    const auto offset = world::scaleVector(strike, halfLength);
    const auto first = world::subtractVectors(up, offset);
    const auto last = world::addVectors(up, offset);
    const auto betweenEnds = [&](Vector3Double direction) {
        return std::abs(world::computeDotProduct(direction, strike)) <=
               halfLength * world::computeDotProduct(direction, up) + tolerance;
    };
    bool containsFirst = true;
    bool containsLast = true;
    for (unsigned edge = 0; edge < corners.size(); ++edge) {
        const auto start = corners[edge];
        const auto finish = corners[(edge + 1) % corners.size()];
        const auto inward = world::normalizeVector(world::computeCrossProduct(start, finish));
        containsFirst = containsFirst && world::computeDotProduct(first, inward) >= -tolerance;
        containsLast = containsLast && world::computeDotProduct(last, inward) >= -tolerance;
        const double startDistance = world::computeDotProduct(start, normal);
        const double finishDistance = world::computeDotProduct(finish, normal);
        if (std::abs(startDistance) <= tolerance && betweenEnds(start)) {
            return true;
        }
        if (startDistance * finishDistance < 0.) {
            const auto crossing = world::addVectors(world::scaleVector(start, std::abs(finishDistance)),
                                                    world::scaleVector(finish, std::abs(startDistance)));
            if (betweenEnds(world::normalizeVector(crossing))) {
                return true;
            }
        }
    }
    return containsFirst || containsLast;
}

void checkAllPairs(int& failures, const world::WorldGrid& grid, FaultSurvey& survey) {
    const bool built = planet::indexFaults(grid, survey) && survey.tracesByCell.size() == grid.totalCellCount;
    requireSimulationCondition(failures, built, "One list per surface cell");
    if (!built) {
        return;
    }
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        std::vector<std::uint32_t> expected;
        for (std::uint32_t trace = 0; trace < survey.traces.size(); ++trace) {
            if (meetsPolygon(survey.traces[trace], grid.cellPolygonCornerDirections[cell])) {
                expected.push_back(trace);
            }
        }
        const auto& actual = survey.tracesByCell[cell];
        if (actual != expected) {
            const auto mismatch = std::ranges::mismatch(expected, actual);
            std::fprintf(stderr, "Cell %u, first differing trace index (-1 means end) expected %d, actual %d\n", cell,
                         mismatch.in1 == expected.end() ? -1 : static_cast<int>(*mismatch.in1),
                         mismatch.in2 == actual.end() ? -1 : static_cast<int>(*mismatch.in2));
            requireSimulationCondition(failures, false, "Exhaustive spherical edge intersections in trace order");
            return;
        }
    }
    requireSimulationCondition(failures, true, "Exhaustive spherical edge intersections in trace order");
}

void checkTouches(int& failures, const world::WorldGrid& grid) {
    FaultSurvey survey;
    const auto check = [&](Vector3Double center, Vector3Double course, const std::vector<std::uint32_t>& expected,
                           const char* description, double lengthInRadii = 0.25) {
        survey.traces.clear();
        appendTrace(grid, survey, center, course, grid.planetRadiusMeters * lengthInRadii);
        checkAllPairs(failures, grid, survey);
        std::vector<std::uint32_t> actual;
        for (std::uint32_t cell = 0; cell < survey.tracesByCell.size(); ++cell) {
            if (!survey.tracesByCell[cell].empty()) {
                actual.push_back(cell);
            }
        }
        requireSimulationCondition(failures, actual == expected, description);
    };
    check({1., 0., 0.}, {0., 1., 0.}, {5, 6, 9, 10}, "Both sides of an internal edge");
    check({1., 0., 0.}, {0., 1., 1.}, {5, 6, 9, 10}, "Four closed cells at a diagonal corner");
    check({1., -0.05, -0.05 + 1.e-10}, {0., 1., 1.}, {5, 9, 10}, "Submillimetre passage through cell 9 only");
    check({1., -0.05, -0.05 - 1.e-10}, {0., 1., 1.}, {5, 6, 10}, "Opposite perturbation visits cell 6 instead");
    check({1., 1., 0.}, {0., 0., 1.}, {7, 11, 45, 46}, "Trace on the seam between positive X and Y");
    check({1., 0.94, -0.06 + 1.e-10}, {0., 1., 1.}, {7, 11, 46}, "Short passage before the seam");
    check({1., 0.94, -0.06 - 1.e-10}, {0., 1., 1.}, {7, 45, 46}, "Short passage after the seam");
    check({1., 0., 0.}, {0., 1., 0.}, {4, 5, 6, 7, 8, 9, 10, 11, 45, 46, 49, 50},
          "Both endpoints just touch other panels", 2.);
    check({1., 0., 0.}, {0., 1., 0.}, {4, 5, 6, 7, 8, 9, 10, 11}, "Both endpoints just miss other panels", 2. - 1.e-10);
    check({1., 1., 1.}, {1., -1., 0.}, {15, 47, 79}, "Third panel touched only at the cube corner");
    survey.traces.front().cellIndex = 79;
    requireSimulationCondition(failures, !planet::indexFaults(grid, survey),
                               "Touching the center does not grant ownership");
}

void checkOpeningAcrossSeam(int& failures, const world::WorldGrid& grid) {
    FaultSurvey survey;
    const double angle = std::numbers::pi / 4. - 1.e-6;
    appendTrace(grid, survey, {std::cos(angle), std::sin(angle), 0.}, {0., 0., 1.}, 40.);
    auto& trace = survey.traces.front();
    trace.depthMeters = 30.;
    trace.openingMeters = 4.;
    const auto point = world::addVectors(trace.frame.originMeters, world::scaleVector(trace.frame.axes[0], 1.5));
    const auto cell = world::locateSurfaceCell(grid, point);
    requireSimulationCondition(failures,
                               trace.cellIndex / 16 == 0 && cell / 16 == 2 &&
                                   planet::describeFaultTrace(trace, point, 10., 0.).at("insideOpening"),
                               "Point on +Y is 0.5 m inside a 4 m opening centred on +X at 10 m depth");
    const bool built = planet::indexFaults(grid, survey);
    const auto reading = planet::describeFaults(survey, grid.totalCellCount, cell, point, 10., 0.);
    requireSimulationCondition(failures,
                               built && !reading.is_null() && reading.at("traces").size() == 1 &&
                                   reading.at("traces").at(0).at("insideOpening"),
                               "Probe finds the opening across the seam away from the centreline");

    // The line traverses +X and +Y below the corner. Only the gap can reach +Z.
    survey.traces.clear();
    appendTrace(grid, survey, {1., 1., 1. - 1.e-6}, {1., -1., 0.}, 40.);
    survey.traces.front().openingMeters = 4.;
    requireSimulationCondition(failures,
                               planet::indexFaults(grid, survey) && survey.tracesByCell[15].size() == 1 &&
                                   survey.tracesByCell[47].size() == 1 && survey.tracesByCell[79].size() == 1,
                               "Opening crosses the cube corner onto a third panel");
    survey.traces.front().openingMeters = .5;
    requireSimulationCondition(failures, planet::indexFaults(grid, survey) && survey.tracesByCell[79].empty(),
                               "Narrowing the opening removes the third panel");
}

void checkWallOverlap(int& failures) {
    const auto grid = world::buildWorldGrid(6, std::array{1.e6, 2.e6}, 1.e6);
    if (!grid) {
        requireSimulationCondition(failures, false, "Six by six panel fixture");
        return;
    }
    FaultSurvey survey;
    const auto append = [&](double opening, double strikeSlip, double verticalSlip) {
        appendTrace(*grid, survey, {1., 0., 0.}, {0., 0., 1.}, 1.6e6);
        auto& trace = survey.traces.back();
        trace.openingMeters = opening;
        trace.strikeSlipMeters = strikeSlip;
        trace.verticalSlipMeters = verticalSlip;
    };
    append(1.6e6, 0., 0.);
    append(1.6e6, -1.4e6, 499.);
    append(1.6e6, 1.6e6, 0.);
    append(1.6e6, 0., -500.);
    append(0., 0., 0.);
    // The outermost internal cut is tan(pi/6) < 0.8, the innermost
    // tan(pi/12) > 0.1. Cell 7 is wholly inside the first gap, off its line.
    const std::vector<std::uint32_t> all{0, 1, 2, 3, 4}, both{0, 1}, full{0}, none{};
    bool matches = planet::indexFaults(*grid, survey);
    for (unsigned cell = 0; matches && cell < grid->totalCellCount; ++cell) {
        const bool line = cell % 6 == 2 || cell % 6 == 3;
        const bool shortOverlap = cell / 6 == 2 || cell / 6 == 3;
        const auto& expected = cell >= 36 ? none : line ? all : shortOverlap ? both : full;
        matches = survey.tracesByCell[cell] == expected;
    }
    requireSimulationCondition(failures, matches, "Exact footprint in marker order for partial, lost and zero gaps");
}

void checkRebuild(int& failures, const world::WorldGrid& grid) {
    FaultSurvey survey;
    checkAllPairs(failures, grid, survey);
    for (std::uint32_t panel = 0; panel < world::centerBlock; ++panel) {
        for (unsigned side = 0; side < 4; ++side) {
            const auto course = world::orientVector(panel, side < 2 ? 1. : 0.25, side < 2 ? -0.25 : 1., 0.);
            const double edge = side % 2 ? 3.95 : 0.05;
            const auto center = world::panelDirection(panel, side < 2 ? edge : 1.27, side < 2 ? 2.45 : edge, 4);
            appendTrace(grid, survey, center, course, grid.planetRadiusMeters * 0.18);
            appendTrace(grid, survey, center, course, grid.planetRadiusMeters * 6.);
        }
        appendTrace(grid, survey, world::orientVector(panel, 0., 0., 1.), world::orientVector(panel, 1., 0., 0.),
                    2. * grid.planetRadiusMeters);
    }
    checkAllPairs(failures, grid, survey);
    FaultSurvey restored{.traces = survey.traces};
    checkAllPairs(failures, grid, restored);
    requireSimulationCondition(failures, restored.tracesByCell == survey.tracesByCell, "Rebuild from traces alone");
    for (auto& trace : restored.traces) {
        for (unsigned axis : {0u, 1u}) {
            trace.frame.axes[axis] = world::scaleVector(trace.frame.axes[axis], -1.);
        }
    }
    checkAllPairs(failures, grid, restored);
    requireSimulationCondition(failures, restored.tracesByCell == survey.tracesByCell, "Reversed strike is invariant");
    restored.traces.back().cellIndex = grid.totalCellCount;
    requireSimulationCondition(failures,
                               !planet::indexFaults(grid, restored) && restored.tracesByCell == survey.tracesByCell,
                               "Invalid last owner cannot publish a partial index");
    for (double invalidLength : {0., -1., std::numeric_limits<double>::quiet_NaN()}) {
        survey.traces.front().lengthMeters = invalidLength;
        requireSimulationCondition(failures, !planet::indexFaults(grid, survey),
                                   "Nonpositive or nonfinite length is rejected");
    }
    survey.traces.front().lengthMeters = 1.;
    survey.traces.front().frame.axes[1] = {};
    requireSimulationCondition(failures, !planet::indexFaults(grid, survey), "A missing direction has no projection");
    survey.traces.clear();
    checkAllPairs(failures, grid, survey);
}

} // namespace

int runFaultIndexTests() {
    int failures = 0;
    const auto grid = world::buildWorldGrid(4, std::array{1.e6, 2.e6}, 1.e6);
    requireSimulationCondition(failures, grid != nullptr, "Four by four panel fixture");
    if (grid) {
        checkTouches(failures, *grid);
        checkOpeningAcrossSeam(failures, *grid);
        checkRebuild(failures, *grid);
        checkWallOverlap(failures);
    }
    return failures;
}

} // namespace derivean::simulation::test
