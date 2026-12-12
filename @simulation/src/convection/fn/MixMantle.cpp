#include "convection/fn/MixMantle.hpp"

#include "convection/fn/FaceTransport.hpp"
#include "interior/fn/ShellGeometry.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "mantle-flow/fn/Flow.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::convection {
namespace {

bool load(mantle::FlowState& state, magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid, bool initial) {
    const auto depths = ocean.layers.size();
    const auto columns = grid.totalCellCount;
    if (depths < 2 || !columns || grid.cellAreasSquareMeters.size() != columns ||
        (!grid.edges.empty() && (grid.cellDirections.size() != columns || grid.cellNorthTangents.size() != columns ||
                                 grid.cellEastTangents.size() != columns))) {
        return false;
    }
    // A zero-duration initialization evaluates rates without building the solve levels.
    if (initial && !std::ranges::all_of(grid.edges, [columns](const auto& edge) {
            return mantle::validSide(edge, columns);
        })) {
        return false;
    }
    const auto count = columns * depths;
    state.mass.resize(count);
    state.specificEnthalpy.resize(count);
    state.exchange.resize(count);
    state.pressure.resize(count);
    state.damping.resize(count);
    state.outward.resize(count);
    state.lateral.resize(grid.edges.size() * depths);
    chemistry::ElementMasses minimum{}, maximum{};
    minimum.fill(1);
    for (std::size_t depth = 0; depth < depths; ++depth) {
        auto& layer = ocean.layers[depth];
        if (layer.cells.size() != columns || layer.portions.size() != columns) {
            return false;
        }
        if (initial && layer.lateralKilogramsPerSecond.empty()) {
            layer.lateralKilogramsPerSecond.resize(grid.edges.size());
        }
        if (layer.lateralKilogramsPerSecond.size() != grid.edges.size()) {
            return false;
        }
        for (std::size_t edge = 0; edge < grid.edges.size(); ++edge) {
            state.lateral[edge * depths + depth] = layer.lateralKilogramsPerSecond[edge];
        }
        const auto& shell = layer.shell;
        if (depth + 1 < depths) {
            auto face = exchangeFace(shell, ocean.layers[depth + 1].shell, grid.planetRadiusMeters,
                                     ocean.layers.back().shell.innerRadiusMeters);
            if (!face) {
                return false;
            }
            state.interfaces.push_back(*face);
        }
        for (std::size_t column = 0; column < columns; ++column) {
            const auto row = column * depths + depth;
            const auto& cell = layer.cells[column];
            const auto& portion = layer.portions[column];
            const double mass =
                interior::cellVolumeCubicMeters(shell, grid, column) * shell.referenceDensityKilogramsPerCubicMeter;
            const double inventory = std::accumulate(portion.elements.begin(), portion.elements.end(), 0.0);
            if (cell.firstPortion != column || cell.portionCount != 1 ||
                !(mass > 0 && std::abs(inventory / mass - 1.0) <= 1e-11 && std::isfinite(portion.enthalpyJoules) &&
                  std::isfinite(math::computeVectorLengthSquared(portion.momentumKilogramMetersPerSecond)))) {
                return false;
            }
            state.mass[row] = mass;
            state.specificEnthalpy[row] = portion.enthalpyJoules / mass;
            state.pressure[row] = cell.dynamicPressurePascals / shell.referenceDensityKilogramsPerCubicMeter;
            state.outward[row] = cell.innerFaceOutwardKilogramsPerSecond;
            for (std::size_t element = 0; element < maximum.size(); ++element) {
                const double fraction = portion.elements[element] / mass;
                if (!(fraction >= 0)) {
                    return false;
                }
                minimum[element] = std::min(minimum[element], fraction);
                maximum[element] = std::max(maximum[element], fraction);
            }
        }
    }
    // A uniform specific inventory is an exact null mode of transport.
    // Allow roundoff from distributing by mass then dividing back out.
    for (std::size_t element = 0; element < maximum.size(); ++element) {
        if (maximum[element] - minimum[element] > 8 * std::numeric_limits<double>::epsilon() * maximum[element]) {
            state.tracers.push_back(element);
        }
    }
    return true;
}

bool exchanges(mantle::FlowState& state, magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid,
               double& fastest) {
    const auto depths = ocean.layers.size();
    fastest = 0;
    for (std::size_t depth = 0; depth + 1 < depths; ++depth) {
        auto& layer = ocean.layers[depth];
        const auto& face = state.interfaces[depth];
        for (std::size_t column = 0; column < grid.totalCellCount; ++column) {
            const auto row = column * depths + depth;
            auto& cell = layer.cells[column];
            const double area = interior::radialFaceAreaSquareMeters(grid, column, layer.shell.innerRadiusMeters);
            const double upper = state.specificEnthalpy[row];
            const double lower = state.specificEnthalpy[row + 1];
            const double exchange =
                area * exchangePerSquareMeterPerSecond(face, ocean.referencePotentialTemperatureKelvin, upper, lower);
            if (!(exchange >= 0 && std::isfinite(exchange))) {
                return false;
            }
            state.exchange[row] = cell.innerFaceExchangeKilogramsPerSecond = exchange;
            cell.innerFaceConvectiveFluxWattsPerSquareMeter = exchange / area * (lower - upper);
            fastest = std::max(fastest, exchange / std::min(state.mass[row], state.mass[row + 1]));
        }
    }
    return true;
}

// Time resolution for the isolated mantle. Count material leaving through
// each actual face once, including the unresolved counterstream. Include
// forcing relative to the local gravitational velocity scale even at rest.
double mixingRate(const mantle::FlowState& state, const magma::MagmaOcean& ocean,
                  const sphere::VoronoiSphereGrid& grid) {
    const auto depths = ocean.layers.size();
    double maximum = 0;
    mantle::Field outgoing(grid.totalCellCount);
    for (std::size_t depth = 0; depth < depths; ++depth) {
        const auto& layer = ocean.layers[depth];
        const double speed = std::sqrt(layer.shell.gravityMetersPerSecondSquared * layer.shell.sampleRadiusMeters);
        std::ranges::fill(outgoing, 0.0);
        for (std::size_t index = 0; index < grid.edges.size(); ++index) {
            const auto& edge = grid.edges[index];
            const double flow = state.lateral[index * depths + depth];
            outgoing[edge.firstCellIndex] += std::max(0.0, flow);
            outgoing[edge.secondCellIndex] += std::max(0.0, -flow);
        }
        for (std::size_t column = 0; column < grid.totalCellCount; ++column) {
            const auto row = column * depths + depth;
            double loss = outgoing[column] + state.exchange[row] + std::max(0.0, -state.outward[row]);
            if (depth > 0) {
                loss += state.exchange[row - 1] + std::max(0.0, state.outward[row - 1]);
            }
            const double acceleration = std::abs(layer.cells[column].buoyancyMetersPerSecondSquared);
            maximum = std::max({maximum, loss / state.mass[row], acceleration / speed});
        }
    }
    return maximum;
}

} // namespace

bool mixMantle(magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid, double startAgeSeconds,
               double durationSeconds, planet::StepProgress* progress) {
    mantle::FlowState state;
    state.progress = progress;
    const bool initial = durationSeconds == 0;
    if (!(startAgeSeconds >= 0 && durationSeconds >= 0 && std::isfinite(startAgeSeconds + durationSeconds)) ||
        !load(state, ocean, grid, initial)) {
        return false;
    }
    double fastest = 0.0;
    if (!exchanges(state, ocean, grid, fastest) || !magma::refreshMagmaOcean(ocean, grid)) {
        return false;
    }
    if (!initial) {
        state.levels = mantle::makeLevels(grid, ocean.layers.size());
        if (state.levels.empty()) {
            return false;
        }
        const double timeScale =
            std::sqrt(grid.planetRadiusMeters / ocean.layers.front().shell.gravityMetersPerSecondSquared);
        double elapsed = 0;
        while (elapsed < durationSeconds) {
            const auto age = startAgeSeconds + elapsed;
            const double seconds = std::min(durationSeconds - elapsed,
                                            (age + std::min(timeScale, fastest > 0 ? 1.0 / fastest : timeScale)) / 8.0);
            if ((progress && progress->cancelled.load()) || !(elapsed + seconds > elapsed) ||
                !mantle::project(state, ocean, grid, seconds) || !mantle::transport(state, ocean, seconds) ||
                !exchanges(state, ocean, grid, fastest) || !magma::refreshMagmaOcean(ocean, grid)) {
                return false;
            }
            elapsed += seconds;
            if (progress) {
                progress->fraction.store(std::log1p(elapsed / (timeScale + startAgeSeconds)) /
                                         std::log1p(durationSeconds / (timeScale + startAgeSeconds)));
            }
        }
        if (!mantle::storeMotion(state, ocean, grid)) {
            return false;
        }
    }
    ocean.maximumNormalizedMixingRatePerSecond = mixingRate(state, ocean, grid);
    return std::isfinite(ocean.maximumNormalizedMixingRatePerSecond);
}

} // namespace derivean::simulation::convection
