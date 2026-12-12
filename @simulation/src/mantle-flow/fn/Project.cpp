#include "mantle-flow/fn/Flow.hpp"

#include "convection/fn/MixingLength.hpp"
#include "interior/fn/ShellGeometry.hpp"
#include "magma/fn/LocalSilicate.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::mantle {
namespace {

// Linear response matched to Bower's two parcel speeds at acceleration |b|.
// The viscous stress tensor is unresolved in this approximation.
bool dampingRates(FlowState& state, const magma::MagmaOcean& ocean) {
    const auto depths = ocean.layers.size();
    for (std::size_t depth = 0; depth < depths; ++depth) {
        const auto& layer = ocean.layers[depth];
        const auto& shell = layer.shell;
        const double length = std::min(ocean.layers.front().shell.outerRadiusMeters - shell.sampleRadiusMeters,
                                       shell.sampleRadiusMeters - ocean.layers.back().shell.innerRadiusMeters);
        const auto interval = magma::meltingInterval(shell.samplePressurePascals);
        if (!interval || !(length > 0.0)) {
            return false;
        }
        for (std::size_t column = 0; column < layer.cells.size(); ++column) {
            const auto& cell = layer.cells[column];
            const double liquid = convection::liquidLogViscosity(
                shell.samplePressurePascals, std::max(cell.temperatureKelvin, interval->liquidusKelvin));
            const double viscosity =
                convection::dynamicViscosityPascalSeconds(layer.portions[column].meltFraction, liquid);
            const double viscous = 18.0 * viscosity / (shell.referenceDensityKilogramsPerCubicMeter * length * length);
            const double inertial = 4.0 * std::sqrt(std::abs(cell.buoyancyMetersPerSecondSquared) / length);
            state.damping[column * depths + depth] = std::max(viscous, inertial);
        }
    }
    return true;
}

} // namespace

// Eliminate the normal velocity on every face in the same anelastic
// momentum balance. The pressure unknown is pressure divided by reference density.
bool project(FlowState& state, const magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid, double seconds) {
    if (!dampingRates(state, ocean)) {
        return false;
    }
    auto& matrix = state.levels.front();
    const auto depths = matrix.depths;
    std::ranges::fill(matrix.storage, 0.0);
    Field load(state.mass.size());
    const auto face = [&](std::size_t from, std::size_t to, double distance, double densityArea, double acceleration,
                          double length, double& flow) {
        // The turbulent terminal speed sqrt(|b|*length)/4 corresponds
        // to quadratic drag 16 |u|u/length. Retain drag as the forcing fades.
        const double drag =
            std::max(0.5 * (state.damping[from] + state.damping[to]), 16.0 * std::abs(flow) / (densityArea * length));
        const double response = seconds / (1.0 + seconds * drag);
        flow = response * (flow / seconds + densityArea * acceleration);
        load[from] -= flow;
        load[to] += flow;
        return response * densityArea / distance;
    };
    for (std::size_t depth = 0; depth + 1 < depths; ++depth) {
        const auto& top = ocean.layers[depth];
        const auto& bottom = ocean.layers[depth + 1];
        const auto& boundary = state.interfaces[depth];
        const double radius = top.shell.innerRadiusMeters;
        const double distance = boundary.separationMeters;
        const double weight = (top.shell.sampleRadiusMeters - radius) / distance;
        for (std::size_t column = 0; column < grid.totalCellCount; ++column) {
            const auto upper = column * depths + depth;
            const double force = std::lerp(top.cells[column].buoyancyMetersPerSecondSquared,
                                           bottom.cells[column].buoyancyMetersPerSecondSquared, weight);
            const auto area = interior::radialFaceAreaSquareMeters(grid, column, radius);
            matrix.below[upper] = matrix.above[upper + 1] =
                face(upper + 1, upper, distance, boundary.densityKilogramsPerCubicMeter * area, force,
                     boundary.lengthMeters, state.outward[upper]);
        }
    }
    for (std::size_t index = 0; index < grid.edges.size(); ++index) {
        const auto& edge = grid.edges[index];
        for (std::size_t depth = 0; depth < depths; ++depth) {
            const auto& shell = ocean.layers[depth].shell;
            const auto area = interior::lateralFaceAreaSquareMeters(shell, grid, index);
            const auto distance = edge.centerDistanceMeters * shell.sampleRadiusMeters / grid.planetRadiusMeters;
            const auto first = edge.firstCellIndex * depths + depth;
            const auto second = edge.secondCellIndex * depths + depth;
            const auto offset = 2 * index * depths + depth;
            matrix.incoming[offset] = matrix.incoming[offset + depths] =
                face(first, second, distance, shell.referenceDensityKilogramsPerCubicMeter * area, 0.0,
                     std::min(grid.planetRadiusMeters - shell.sampleRadiusMeters,
                              shell.sampleRadiusMeters - ocean.layers.back().shell.innerRadiusMeters),
                     state.lateral[index * depths + depth]);
        }
    }
    // Correct the actual face residual a second time if the hydrostatic
    // pressure and body force nearly cancel. Retain the correction separately
    // until it has been applied to the fluxes.
    Field correction = state.pressure;
    for (unsigned iteration = 0; iteration < 2; ++iteration) {
        if (!solvePressure(state.levels, load, correction, state.progress)) {
            return false;
        }
        std::ranges::fill(load, 0.0);
        double maximum = 0;
        for (std::size_t row = 0; row < state.mass.size(); ++row) {
            state.pressure[row] = iteration == 0 ? correction[row] : state.pressure[row] + correction[row];
            if (row + 1 < state.mass.size()) {
                auto& flow = state.outward[row];
                flow += matrix.below[row] * (correction[row + 1] - correction[row]);
                load[row] += flow;
                load[row + 1] -= flow;
                maximum = std::max(maximum, std::abs(flow));
            }
        }
        for (std::size_t index = 0; index < grid.edges.size(); ++index) {
            const auto& edge = grid.edges[index];
            for (std::size_t depth = 0; depth < depths; ++depth) {
                const auto first = edge.firstCellIndex * depths + depth;
                const auto second = edge.secondCellIndex * depths + depth;
                auto& flow = state.lateral[index * depths + depth];
                flow += matrix.incoming[2 * index * depths + depth] * (correction[first] - correction[second]);
                load[first] -= flow;
                load[second] += flow;
                maximum = std::max(maximum, std::abs(flow));
            }
        }
        if (std::ranges::all_of(load, [maximum](double value) {
                return std::abs(value) <= 1e-9 * maximum;
            })) {
            break;
        }
        std::ranges::fill(correction, 0.0);
    }
    return balanceFluxes(state);
}

} // namespace derivean::simulation::mantle
