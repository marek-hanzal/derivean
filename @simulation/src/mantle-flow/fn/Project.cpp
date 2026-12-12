#include "mantle-flow/fn/Flow.hpp"

#include "convection/fn/MixingLength.hpp"
#include "interior/fn/ShellGeometry.hpp"
#include "magma/fn/LocalSilicate.hpp"
#include "mantle-solve/fn/Distribute.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::mantle {
namespace {

// Linear response matched to Bower's two parcel speeds at acceleration |b|.
// The viscous stress tensor is unresolved in this approximation.
bool dampingRates(FlowState& state, const magma::MagmaOcean& ocean) {
    const auto depths = ocean.layers.size();
    std::atomic<bool> valid{true};
    distribute(state.levels.front(), depths, [&](std::size_t begin, std::size_t end) noexcept {
        for (auto depth = begin; depth < end; ++depth) {
            const auto& layer = ocean.layers[depth];
            const auto& shell = layer.shell;
            const double length = std::min(ocean.layers.front().shell.outerRadiusMeters - shell.sampleRadiusMeters,
                                           shell.sampleRadiusMeters - ocean.layers.back().shell.innerRadiusMeters);
            const auto interval = magma::meltingInterval(shell.samplePressurePascals);
            if (!interval || !(length > 0.0)) {
                valid.store(false, std::memory_order_relaxed);
                return;
            }
            for (std::size_t column = 0; column < layer.cells.size(); ++column) {
                const auto& cell = layer.cells[column];
                const double liquid = convection::liquidLogViscosity(
                    shell.samplePressurePascals, std::max(cell.temperatureKelvin, interval->liquidusKelvin));
                const double viscosity =
                    convection::dynamicViscosityPascalSeconds(layer.portions[column].meltFraction, liquid);
                const double viscous =
                    18.0 * viscosity / (shell.referenceDensityKilogramsPerCubicMeter * length * length);
                const double inertial = 4.0 * std::sqrt(std::abs(cell.buoyancyMetersPerSecondSquared) / length);
                state.damping[column * depths + depth] = std::max(viscous, inertial);
            }
        }
    });
    return valid.load(std::memory_order_relaxed);
}

// Faces have one writer. Gather into their incident volumes only after
// all streams exist, preserving the original radial and edge order.
void collectLoad(const FlowState& state, Field& load) {
    const auto& matrix = state.levels.front();
    const auto depths = matrix.depths;
    distribute(matrix, matrix.firstSide.size() - 1, [&](std::size_t begin, std::size_t end) noexcept {
        for (auto column = begin; column < end; ++column) {
            const auto first = column * depths;
            for (std::size_t depth = 0; depth < depths; ++depth) {
                const auto row = first + depth;
                load[row] = depth == 0 ? 0.0 : 0.0 - state.outward[row - 1];
                if (depth + 1 < depths) {
                    load[row] += state.outward[row];
                }
            }
            for (auto cursor = matrix.firstSide[column]; cursor < matrix.firstSide[column + 1]; ++cursor) {
                const auto side = matrix.sides[cursor];
                const auto offset = side / 2 * depths;
                for (std::size_t depth = 0; depth < depths; ++depth) {
                    const double stream = state.lateral[offset + depth];
                    load[first + depth] += side % 2 ? stream : -stream;
                }
            }
        }
    });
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
        return response * densityArea / distance;
    };
    distribute(matrix, grid.totalCellCount, [&](std::size_t begin, std::size_t end) noexcept {
        for (std::size_t depth = 0; depth + 1 < depths; ++depth) {
            const auto& top = ocean.layers[depth];
            const auto& bottom = ocean.layers[depth + 1];
            const auto& boundary = state.interfaces[depth];
            const double radius = top.shell.innerRadiusMeters;
            const double distance = boundary.separationMeters;
            const double weight = (top.shell.sampleRadiusMeters - radius) / distance;
            for (auto column = begin; column < end; ++column) {
                const auto upper = column * depths + depth;
                const double force = std::lerp(top.cells[column].buoyancyMetersPerSecondSquared,
                                               bottom.cells[column].buoyancyMetersPerSecondSquared, weight);
                const auto area = interior::radialFaceAreaSquareMeters(grid, column, radius);
                matrix.below[upper] = matrix.above[upper + 1] =
                    face(upper + 1, upper, distance, boundary.densityKilogramsPerCubicMeter * area, force,
                         boundary.lengthMeters, state.outward[upper]);
            }
        }
    });
    distribute(matrix, grid.edges.size(), [&](std::size_t begin, std::size_t end) noexcept {
        for (auto index = begin; index < end; ++index) {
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
    });
    collectLoad(state, load);
    // Near hydrostatic balance a second correction may be needed. It
    // has a different load but exactly the same face response.
    if (!factor(state.levels, true)) {
        return false;
    }
    Field correction = state.pressure;
    for (unsigned iteration = 0; iteration < 2; ++iteration) {
        if (!solvePressure(state.levels, load, correction, state.progress)) {
            return false;
        }
        std::atomic<double> maximum{0.0};
        distribute(matrix, grid.totalCellCount, [&](std::size_t begin, std::size_t end) noexcept {
            double largest = 0.0;
            for (auto row = begin * depths; row < end * depths; ++row) {
                state.pressure[row] = iteration == 0 ? correction[row] : state.pressure[row] + correction[row];
                if ((row + 1) % depths != 0) {
                    auto& flow = state.outward[row];
                    flow += matrix.below[row] * (correction[row + 1] - correction[row]);
                    largest = std::max(largest, std::abs(flow));
                }
            }
            const auto firstEdge = grid.edges.size() * begin / grid.totalCellCount;
            const auto lastEdge = grid.edges.size() * end / grid.totalCellCount;
            for (auto index = firstEdge; index < lastEdge; ++index) {
                const auto& edge = grid.edges[index];
                for (std::size_t depth = 0; depth < depths; ++depth) {
                    const auto first = edge.firstCellIndex * depths + depth;
                    const auto second = edge.secondCellIndex * depths + depth;
                    auto& flow = state.lateral[index * depths + depth];
                    flow += matrix.incoming[2 * index * depths + depth] * (correction[first] - correction[second]);
                    largest = std::max(largest, std::abs(flow));
                }
            }
            double previous = maximum.load(std::memory_order_relaxed);
            while (previous < largest && !maximum.compare_exchange_weak(previous, largest, std::memory_order_relaxed)) {
            }
        });
        collectLoad(state, load);
        if (std::ranges::all_of(load, [maximum = maximum.load()](double value) {
                return std::abs(value) <= 1e-9 * maximum;
            })) {
            break;
        }
        std::ranges::fill(correction, 0.0);
    }
    return balanceFluxes(state);
}

} // namespace derivean::simulation::mantle
