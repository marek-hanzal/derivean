#include "SimulationTestSupport.hpp"
#include "buoyancy-spectrum/fn/BuoyancyOperator.hpp"
#include "mantle-circulation/fn/CirculationGeometry.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "relief-potential/fn/ReliefPotential.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <format>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace planet;
using Pair = std::array<double, 2>;
using Field = std::vector<Pair>;

// Reconstruct the two surface fluxes from the 3D faces, independently of
// the compressed transform, its bound and the eliminated equation.
Field divergence(const world::WorldGrid& grid, const Field& potential, std::vector<MantleEdge>* edges = nullptr) {
    Field result(grid.totalCellCount);
    const auto visit = [&](const MantleEdge& edge, const CirculationEdge& face) {
        if (edges) {
            edges->push_back(edge);
        }
        for (unsigned field = 0; field < 2; ++field) {
            const auto sample = [&](std::uint32_t cell) {
                return potential[cell][field];
            };
            const double drop = sampleFaceNormal(face.first, sample) - sampleFaceNormal(face.second, sample);
            const double flux = drop * face.edgeAngle / (face.firstProjection + face.secondProjection);
            result[edge.first][field] += flux;
            result[edge.second][field] -= flux;
        }
        return true;
    };
    if (!visitCirculationEdges(grid, circulationScale(grid.totalCellCount), visit, [](auto, const auto&) {
            return true;
        })) {
        throw std::runtime_error("Missing surface flux");
    }
    for (std::size_t cell = 0; cell < result.size(); ++cell) {
        for (double& value : result[cell]) {
            value *= grid.planetRadiusMeters * grid.planetRadiusMeters / grid.cellAreasSquareMeters[cell];
        }
    }
    return result;
}

void compare(int& failures, const world::WorldGrid& grid, const Field& received, const Field& expected,
             const char* description) {
    for (unsigned field = 0; field < 2; ++field) {
        double mean{}, balance{};
        for (std::size_t cell = 0; cell < expected.size(); ++cell) {
            const double fraction = grid.cellAreasSquareMeters[cell] / grid.totalSurfaceAreaSquareMeters;
            mean += fraction * expected[cell][field];
            balance += fraction * received[cell][field];
        }
        double error{}, scale{};
        for (std::size_t cell = 0; cell < expected.size(); ++cell) {
            const double area = grid.cellAreasSquareMeters[cell];
            const double target = expected[cell][field] - mean;
            const double difference = target - received[cell][field];
            scale += area * target * target;
            error += area * difference * difference;
        }
        const auto label = std::format("W={} field {} {}", grid.panelWidth, field, description);
        // Allow for cancellation through the grounded solve and independently
        // sampled fluxes, still five orders tighter than the runtime budget.
        requireSimulationNear(failures, label.c_str(), std::sqrt(error / scale), 0., 1.e-8, "relative");
        requireSimulationNear(failures, (label + " area mean").c_str(),
                              balance / std::sqrt(scale / grid.totalSurfaceAreaSquareMeters), 0., 1.e-10, "relative");
    }
}

void checkGrid(int& failures, const world::WorldGrid& grid, ReliefWorkspace& workspace) {
    const auto count = grid.totalCellCount;
    const auto width = grid.panelWidth;
    const auto axis = world::normalizeVector({2., -3., 5.});
    Field expected(count), mixed(count);
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const double cosine = world::computeDotProduct(grid.cellDirections[cell], axis);
        const double checker = (cell % width + cell / width) % 2 ? 1. : -1.;
        expected[cell] = {1000. * (3. * cosine * cosine - 1.), 0.1 * checker};
        mixed[cell] = {12. + cosine + 0.02 * checker, cell + 1 == count ? 100. : 0.};
    }
    std::vector<MantleEdge> edges;
    auto input = divergence(grid, expected, &edges);
    for (auto& pair : input) {
        pair[0] += 321.;
        pair[1] -= 0.75;
    }
    const auto transform = buildBuoyancyOperator(grid, edges).value();
    if (!reliefPotential(grid, transform, input, workspace) || workspace.potential.size() != count) {
        throw std::runtime_error(std::format("W={} manufactured data rejected", width));
    }
    compare(failures, grid, workspace.potential, expected, "smooth and checker solutions");
    const auto first = workspace.potential;
    const auto factors = workspace.factors;
    if (!reliefPotential(grid, factors->transform, mixed, workspace)) {
        throw std::runtime_error(std::format("W={} mixed data rejected", width));
    }
    compare(failures, grid, divergence(grid, workspace.potential), mixed, "mixed and isolated forcing");
    requireSimulationCondition(failures,
                               reliefPotential(grid, transform, input, workspace) && workspace.factors == factors &&
                                   workspace.potential == first,
                               "Equal external transform reuses factors and exactly replays both fields");
    ReliefWorkspace shared;
    shared.factors = factors;
    requireSimulationCondition(failures,
                               reliefPotential(grid, shared.factors->transform, input, shared) &&
                                   shared.factors == factors && shared.potential == first,
                               "A fresh advance shares immutable elimination factors");
    if (!reliefPotential(grid, shared.factors->transform, shared.potential, shared)) {
        throw std::runtime_error("Previous solution as forcing rejected");
    }
    compare(failures, grid, divergence(grid, shared.potential), first, "reused input and operator");
    std::ranges::fill(input, Pair{0.1, -999.9});
    requireSimulationCondition(
        failures, reliefPotential(grid, transform, input, workspace) && workspace.potential == Field(count),
        "Unequal areas preserve both constant fields exactly");
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        input[cell][1] = mixed[cell][1];
    }
    requireSimulationCondition(failures,
                               reliefPotential(grid, transform, input, workspace) &&
                                   std::ranges::all_of(workspace.potential,
                                                       [](const Pair& value) {
                                                           return value[0] == 0.;
                                                       }),
                               "An isolated impulse cannot leak into the other field");
}

void checkRejections(int& failures, world::WorldGrid grid, ReliefWorkspace& workspace) {
    const auto original = workspace.factors;
    const auto transform = original->transform;
    const auto previous = workspace.potential;
    auto invalid = transform;
    Field input(grid.totalCellCount, Pair{0., 1.});
    input.back()[0] = 100.;
    const auto reject = [&](const char* description) {
        requireSimulationCondition(failures,
                                   !reliefPotential(grid, invalid, input, workspace) &&
                                       workspace.potential == previous && workspace.factors == original,
                                   description);
    };
    input.front()[1] = std::numeric_limits<double>::quiet_NaN();
    reject("Reject a nonfinite origin");
    input.front()[1] = 1.;
    input.back()[0] = std::numeric_limits<double>::infinity();
    reject("Reject a nonfinite grounded cell");
    input.pop_back();
    reject("Reject a short forcing field");
    input.push_back({100., 1.});
    invalid.starts[1] = 0;
    reject("Reject an empty compressed row");
    invalid = transform;
    invalid.indices.back() = grid.totalCellCount;
    reject("Reject a neighbor outside the supplied grid");
    invalid = transform;
    invalid.weights.back() = std::numeric_limits<double>::quiet_NaN();
    reject("Reject a nonfinite coefficient even with warm factors");
    invalid = transform;
    invalid.weights[2] += 0.125;
    invalid.weights[1] -= 0.125;
    reject("Reject a nonconservative operator using the grounded equation");
    invalid = transform;
    invalid.bound = 0.;
    reject("Reject a missing scale");
    invalid = transform;
    const auto area = grid.cellAreasSquareMeters.front();
    grid.cellAreasSquareMeters.front() = 0.;
    reject("Reject a zero area");
    grid.cellAreasSquareMeters.front() = area;
    requireSimulationCondition(failures, !prepareReliefFactors({}), "Reject an empty operator");
    std::ranges::fill(invalid.weights, 0.);
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        invalid.weights[invalid.starts[cell]] = 1.;
    }
    reject("Reject a singular grounded inverse");
    // Three isolated pairs preserve both constants and equal areas, but fixing
    // the last potential leaves two other independent constants.
    BuoyancyOperator disconnected;
    disconnected.bound = 2.;
    for (std::uint32_t cell = 0; cell < 6; ++cell) {
        disconnected.starts.push_back(2 * cell);
        disconnected.indices.insert(disconnected.indices.end(), {cell, cell ^ 1u});
        disconnected.weights.insert(disconnected.weights.end(), {0., 1.});
    }
    disconnected.starts.push_back(12);
    requireSimulationCondition(failures, !prepareReliefFactors(disconnected),
                               "Reject a zero pivot after elimination in a disconnected graph");
    const auto smaller = world::buildWorldGrid(2, referenceRadiiMeters, planetReferenceRadiusMeters);
    requireSimulationCondition(
        failures, !reliefPotential(*smaller, original->transform, Field(smaller->totalCellCount), workspace),
        "Reject cached factors from a different resolution");
    input.front()[1] = -2.;
    auto scaled = transform;
    scaled.bound *= 2.;
    if (!reliefPotential(grid, scaled, input, workspace)) {
        throw std::runtime_error("Changed scale rejected");
    }
    requireSimulationCondition(failures, workspace.factors != original, "New operator replaces same-sized factors");
    for (auto& pair : workspace.potential) {
        for (auto& value : pair) {
            value *= 2.;
        }
    }
    compare(failures, grid, divergence(grid, workspace.potential), input, "changed bound");
}

} // namespace

int runReliefPotentialTests() {
    int failures{};
    ReliefWorkspace workspace;
    for (unsigned width : {1u, 2u, 7u, 42u}) {
        const auto grid = world::buildWorldGrid(width, referenceRadiiMeters, planetReferenceRadiusMeters);
        checkGrid(failures, *grid, workspace);
        if (width == 7) {
            checkRejections(failures, *grid, workspace);
        }
    }
    return failures;
}

} // namespace derivean::simulation::test
