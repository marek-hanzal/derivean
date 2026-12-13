#include "SimulationTestSupport.hpp"
#include "mantle-circulation/fn/MantleCirculation.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {

std::vector<planet::MantleEdge> orderedEdges(const world::WorldGrid& grid) {
    std::vector<planet::MantleEdge> edges;
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const auto neighbors = world::surfaceNeighbors(grid, cell);
        for (unsigned side = 0; side < neighbors.size(); ++side) {
            const auto neighbor = neighbors[side];
            if (neighbor > cell) {
                const auto reverse = world::surfaceNeighbors(grid, neighbor);
                const auto opposite = std::ranges::find(reverse, cell) - reverse.begin();
                edges.push_back({cell, neighbor, side, static_cast<unsigned>(opposite)});
            }
        }
    }
    return edges;
}

void checkFaceRates(int& failures, const world::WorldGrid& grid, std::span<const planet::MantleEdge> edges,
                    std::span<const double> rates, std::span<const planet::MantleMotion> motions) {
    // At a given depth the top of the loop below competes with the bottom
    // of the loop above. Radial faces sum the four incident signed loops.
    const auto columns = grid.totalCellCount;
    const auto layers = motions.size() / columns;
    std::vector<std::array<double, 6>> faces(motions.size());
    for (std::size_t layer = 0; layer < layers; ++layer) {
        for (std::size_t index = 0; index < edges.size(); ++index) {
            const auto& edge = edges[index];
            const double below = layer > 0 ? rates[(layer - 1) * edges.size() + index] : 0.;
            const double above = layer + 1 < layers ? rates[layer * edges.size() + index] : 0.;
            auto& first = faces[layer * columns + edge.first];
            auto& second = faces[layer * columns + edge.second];
            first[edge.firstSide] = below - above;
            second[edge.secondSide] = above - below;
            first[4] -= below;
            first[5] += above;
            second[4] += below;
            second[5] -= above;
        }
    }
    for (std::size_t index = 0; index < motions.size(); ++index) {
        const auto& expected = motions[index].outwardVolumeRateCubicMetersPerSecond;
        for (unsigned side = 0; side < expected.size(); ++side) {
            if (faces[index][side] != expected[side]) {
                const auto detail = std::format(
                    "Cell {}, layer {}, side {} reconstructed from loops: {} m³/s, expected exactly {} m³/s",
                    index % columns, index / columns, side, faces[index][side], expected[side]);
                requireSimulationCondition(failures, false, detail.c_str());
                return;
            }
        }
    }
    requireSimulationCondition(failures, true,
                               "All six signed face rates match exactly across all depths and panel joins");
}

} // namespace

int runMantleLoopRatesTests() {
    int failures = 0;
    constexpr std::array radii{4.e6, 5.e6, 5.7e6, 5.9e6, 6.e6, 7.e6};
    const auto grid = world::buildWorldGrid(3, radii, 6.e6);
    auto edges = orderedEdges(*grid);
    const auto geometry = planet::prepareMantleCirculation(*grid, edges);
    requireSimulationCondition(failures, geometry && edges.size() == 2 * grid->totalCellCount,
                               "Prepare two edges per column in surface neighbor order");
    if (!geometry) {
        return failures;
    }
    std::vector<planet::MantleResponse> responses(4 * grid->totalCellCount, {4000., 0., 0.1});
    for (std::size_t index = 0; index < responses.size(); ++index) {
        const auto direction = grid->cellDirections[index % grid->totalCellCount];
        const auto layer = index / grid->totalCellCount;
        responses[index].buoyancyMetersPerSecondSquared =
            0.01 * (direction.coordinateX + layer * direction.coordinateY);
        if (layer >= 2) {
            responses[index].dynamicViscosityPascalSeconds = 1.e21;
        }
    }
    std::vector<double> rates(3 * edges.size(), std::numeric_limits<double>::quiet_NaN());
    std::vector<double> resistance(edges.size());
    const auto solve = [&]() {
        return planet::mantleLoopRates(*geometry, responses, rates, resistance);
    };
    requireSimulationCondition(failures, solve(), "Solve all three loop depths with liquid and solid resistance");
    const auto motions = planet::mantleCirculation(*grid, responses).value();
    checkFaceRates(failures, *grid, edges, rates, motions);
    const auto original = rates;
    const auto originalResistance = resistance;
    requireSimulationCondition(
        failures,
        std::ranges::all_of(resistance,
                            [](double value) {
                                return value > 0. && std::isfinite(value);
                            }) &&
            !planet::mantleLoopRates(*geometry, responses, rates, std::span(resistance).subspan(1)),
        "One finite resistance for each upper loop");
    for (auto& response : responses) {
        response.buoyancyMetersPerSecondSquared *= -1.;
    }
    requireSimulationCondition(failures,
                               solve() && resistance == originalResistance &&
                                   std::ranges::equal(rates, original,
                                                      [](double reversed, double forward) {
                                                          return reversed == -forward;
                                                      }) &&
                                   *std::ranges::min_element(rates) < 0. && *std::ranges::max_element(rates) > 0.,
                               "Reversing buoyancy reverses every signed loop on the same geometry");
    for (auto& response : responses) {
        response.buoyancyMetersPerSecondSquared = 0.;
    }
    requireSimulationCondition(failures,
                               solve() && std::ranges::all_of(rates,
                                                              [](double rate) {
                                                                  return rate == 0.;
                                                              }),
                               "A stationary interval overwrites all previous rates with exact zeros");

    responses.back().dynamicViscosityPascalSeconds = 0.;
    requireSimulationCondition(failures, !solve(), "Reject zero viscosity in the uppermost layer");
    responses.back() = {4000., std::numeric_limits<double>::max(), 0.1};
    requireSimulationCondition(failures, !solve(), "Reject overflow of a pressure head during a cached interval");
    responses.back().buoyancyMetersPerSecondSquared = 0.;
    requireSimulationCondition(failures, !planet::mantleLoopRates(*geometry, responses, std::span(rates).subspan(1)),
                               "Reject an incomplete loop output");
    responses.pop_back();
    requireSimulationCondition(failures, !solve(), "Reject an incomplete forcing field");
    std::swap(edges[0], edges[1]);
    requireSimulationCondition(failures, !planet::prepareMantleCirculation(*grid, edges), "Reject reordered edges");
    std::swap(edges[0], edges[1]);
    edges.back().secondSide = (edges.back().secondSide + 1) % 4;
    requireSimulationCondition(failures, !planet::prepareMantleCirculation(*grid, edges),
                               "Reject a wrong reciprocal side");
    edges.pop_back();
    requireSimulationCondition(failures, !planet::prepareMantleCirculation(*grid, edges), "Reject a missing edge");
    return failures;
}

} // namespace derivean::simulation::test
