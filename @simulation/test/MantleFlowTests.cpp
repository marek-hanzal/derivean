#include "SimulationTestSupport.hpp"
#include "mantle-flow/fn/Flow.hpp"
#include "mantle-solve/service/ColumnTeam.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>

namespace derivean::simulation::test {
namespace {

enum class CircuitLayout { SharedSide, SplitSide, SplitColumn };

// Two unit solid angles. Partition one by 1:2, either only at the
// interface or with independent pressure, mass and tracer reservoirs.
void checkCircuit(int& failures, double driving, CircuitLayout layout) {
    const bool refined = layout == CircuitLayout::SplitColumn;
    sphere::VoronoiSphereGrid grid;
    grid.planetRadiusMeters = 3.0;
    grid.totalCellCount = refined ? 3 : 2;
    grid.cellAreasSquareMeters = {9, refined ? 3.0 : 9.0};
    if (refined) {
        grid.cellAreasSquareMeters.push_back(6);
    }
    const auto append = [&](unsigned first, unsigned second, double length) {
        sphere::VoronoiSphereEdge edge{};
        edge.firstCellIndex = first;
        edge.secondCellIndex = second;
        edge.edgeLengthMeters = length;
        edge.centerDistanceMeters = 3.0;
        grid.edges.push_back(edge);
    };
    if (layout == CircuitLayout::SharedSide) {
        append(0, 1, 3);
    } else {
        append(0, 1, 1);
        append(0, refined ? 2 : 1, 2);
    }
    if (refined) {
        append(1, 2, 1);
    }
    magma::MagmaOcean ocean;
    ocean.referencePotentialTemperatureKelvin = 3000;
    constexpr double density = 3000;
    for (double radius : {2.5, 1.5}) {
        auto& layer = ocean.layers.emplace_back();
        layer.shell.sampleRadiusMeters = radius;
        layer.shell.outerRadiusMeters = radius + 0.5;
        layer.shell.innerRadiusMeters = radius - 0.5;
        layer.shell.referenceDensityKilogramsPerCubicMeter = density;
        layer.cells.resize(grid.totalCellCount);
        layer.portions.resize(grid.totalCellCount);
        for (unsigned column = 0; column < grid.totalCellCount; ++column) {
            layer.cells[column].temperatureKelvin = 3000;
            layer.cells[column].buoyancyMetersPerSecondSquared = column == 0 ? driving : -driving;
            layer.portions[column].meltFraction = 1;
        }
    }
    mantle::FlowState state;
    state.levels = mantle::makeLevels(grid, 2);
    if (refined) {
        mantle::assignColumnTeam(state.levels.front(), std::make_shared<mantle::ColumnTeam>(2));
    }
    state.interfaces.push_back({{1800, 2200}, 0, 3000, 1, density, 0, 1, 1});
    for (double area : grid.cellAreasSquareMeters) {
        state.mass.push_back(19000 * area / 9);
        state.mass.push_back(7000 * area / 9);
    }
    state.outward.resize(state.mass.size());
    state.lateral.resize(grid.edges.size() * 2);
    state.pressure.resize(state.mass.size());
    state.damping.resize(state.mass.size());
    state.exchange.resize(state.mass.size());
    if (!mantle::project(state, ocean, grid, 1)) {
        requireSimulationCondition(failures, false, "Closed pressure balance");
        return;
    }
    // Summing momentum around the loop eliminates pressure exactly.
    // The lateral distances equal their face areas here, the two radial
    // faces have area 4 m². All centres are 0.5 m from a boundary.
    const double resistance = 1 + 4 * std::sqrt(std::abs(driving) / 0.5);
    const double expected = 2 * driving * density / (2.5 * resistance);
    double top = 0, bottom = 0;
    for (std::size_t edge = 0; edge < grid.edges.size(); ++edge) {
        if (grid.edges[edge].firstCellIndex != 0) {
            requireSimulationNear(failures, "Equal sibling pressures", state.lateral[edge * 2], 0, 1e-10, "kg/s");
            continue;
        }
        top += state.lateral[edge * 2];
        bottom += state.lateral[edge * 2 + 1];
        requireSimulationNear(failures, "Subface shares mass by area", state.lateral[edge * 2],
                              expected * grid.edges[edge].edgeLengthMeters / 3, 1e-10, "kg/s");
    }
    requireSimulationNear(failures, "Rising flow", state.outward[0], expected, 1e-10, "kg/s");
    for (std::size_t column = 1; column < grid.totalCellCount; ++column) {
        requireSimulationNear(failures, "Descending flow", state.outward[column * 2],
                              -expected * grid.cellAreasSquareMeters[column] / 9, 1e-10, "kg/s");
    }
    requireSimulationNear(failures, "Upper flow", top, expected, 1e-10, "kg/s");
    requireSimulationNear(failures, "Lower return", bottom, -expected, 1e-10, "kg/s");
    requireSimulationNear(failures, "Pressure difference along top", state.pressure[0] - state.pressure[2],
                          resistance * expected / density, 1e-12, "m²/s²");
    if (driving <= 0) {
        return;
    }
    // A unit tracer at the top of the hot column. Eliminate the three
    // downstream reservoirs analytically to predict the upstream fraction.
    state.tracers = {chemistry::silicon, chemistry::magnesium};
    state.specificEnthalpy.assign(state.mass.size(), 2e6);
    for (std::size_t row = 0; row < state.mass.size(); ++row) {
        auto& portion = ocean.layers[row % 2].portions[row / 2];
        portion.elements[row == 0 ? chemistry::silicon : chemistry::magnesium] = state.mass[row];
    }
    const double seconds = 70000.0 / expected;
    if (!mantle::transport(state, ocean, seconds)) {
        requireSimulationCondition(failures, false, "High Courant joint transport");
        return;
    }
    const double upper = 70.0 / 89.0, lower = 70.0 / 77.0;
    const double source = (1 - upper) / (1 - upper * upper * lower * lower);
    const double fractions[] = {source, source * upper * lower * lower, source * upper, source * upper * lower};
    double silicon = 0;
    for (std::size_t row = 0; row < state.mass.size(); ++row) {
        const auto& elements = ocean.layers[row % 2].portions[row / 2].elements;
        silicon += elements[chemistry::silicon];
        requireSimulationNear(failures, "Upwind loop tracer", elements[chemistry::silicon] / state.mass[row],
                              fractions[row < 4 ? row : row - 2], 1e-11, "fraction");
        requireSimulationNear(failures, "Mass preserved in every volume",
                              elements[chemistry::silicon] + elements[chemistry::magnesium], state.mass[row], 1e-8,
                              "kg");
    }
    requireSimulationNear(failures, "Global tracer budget", silicon, 19000, 1e-8, "kg");
}

// Small irregular operator, independent of planet history. Nonuniform
// weights exercise both sweep directions and multiple coarse levels.
void checkParallelSweeps(int& failures) {
    const auto grid = sphere::buildVoronoiSphereGridForSubdivisionLevel(1, 1000.0);
    auto levels = mantle::makeLevels(grid, 5);
    auto& matrix = levels.front();
    mantle::Field load(matrix.storage.size());
    for (std::size_t row = 0; row < load.size(); ++row) {
        load[row] = static_cast<double>(row % 13) - 6.0;
        matrix.storage[row] = 2.0 + row % 5;
        if ((row + 1) % matrix.depths != 0) {
            matrix.below[row] = 1.0 + row % 3;
            matrix.above[row + 1] = 0.5 + row % 7;
        }
    }
    for (std::size_t side = 0; side < matrix.incoming.size(); ++side) {
        matrix.incoming[side] = 0.125 * (side % 17);
    }
    mantle::Field reference(load.size()), product(load.size());
    if (!mantle::factor(levels, false)) {
        requireSimulationCondition(failures, false, "Serial column factorization");
        return;
    }
    mantle::precondition(levels, load, reference);
    mantle::multiply(matrix, reference, product);
    for (const auto participants : {2, 4}) {
        auto team = std::make_shared<mantle::ColumnTeam>(participants);
        for (auto& level : levels) {
            mantle::assignColumnTeam(level, team);
        }
        mantle::Field actual(load.size(), 17.0), applied(load.size());
        requireSimulationCondition(failures, mantle::factor(levels, false), "Parallel column factorization");
        mantle::precondition(levels, load, actual);
        mantle::multiply(matrix, actual, applied);
        requireSimulationCondition(failures, actual == reference && applied == product,
                                   "Parallel sweeps and products retain serial arithmetic order");
    }
}

} // namespace

int runMantleFlowTests() {
    int failures = 0;
    checkParallelSweeps(failures);
    checkCircuit(failures, 0, CircuitLayout::SharedSide);
    checkCircuit(failures, 0.005, CircuitLayout::SharedSide);
    checkCircuit(failures, -0.005, CircuitLayout::SharedSide);
    checkCircuit(failures, 0.005, CircuitLayout::SplitSide);
    checkCircuit(failures, 0.005, CircuitLayout::SplitColumn);
    return failures;
}
} // namespace derivean::simulation::test
