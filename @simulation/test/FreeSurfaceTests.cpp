// 269 lines. One shared sector and edge fixture checks the load, relaxation, seams and simultaneous bounds.
#include "SimulationTestSupport.hpp"
#include "free-surface/fn/FreeSurface.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::test {
namespace {

constexpr double density = 3300.;
constexpr double gravity = 10.;
constexpr double viscosity = 1.e21;

struct SurfaceCase {
    const world::WorldGrid& grid;
    std::vector<planet::MantleEdge> edges;
    std::vector<planet::MantleResponse> responses;
    std::vector<double> heights;
    std::vector<double> requests;
    std::vector<double> changes;
};

SurfaceCase surfaceCase(const world::WorldGrid& grid) {
    const auto count = grid.totalCellCount;
    SurfaceCase state{grid,
                      {},
                      std::vector<planet::MantleResponse>(4 * count, {density, 0., viscosity}),
                      std::vector<double>(count),
                      std::vector<double>(2 * count),
                      std::vector<double>(count)};
    for (unsigned cell = 0; cell < count; ++cell) {
        const auto adjacent = world::surfaceNeighbors(grid, cell);
        for (unsigned side = 0; side < 4; ++side) {
            const auto other = adjacent[side];
            if (other > cell) {
                const auto neighbors = world::surfaceNeighbors(grid, other);
                const auto reverse = std::ranges::find(neighbors, cell) - neighbors.begin();
                state.edges.push_back({cell, other, side, static_cast<unsigned>(reverse)});
            }
        }
    }
    return state;
}

bool measure(SurfaceCase& state, double seconds) {
    if (!planet::freeSurfaceTransfer(state.grid, state.edges, state.responses, state.heights, density, gravity, seconds,
                                     state.requests)) {
        return false;
    }
    std::ranges::fill(state.changes, 0.);
    for (std::size_t index = 0; index < state.edges.size(); ++index) {
        state.changes[state.edges[index].first] -= state.requests[index];
        state.changes[state.edges[index].second] += state.requests[index];
    }
    return true;
}

double massChange(double area, double radius, double height) {
    const double ratio = height / radius;
    return density * area * height * (1. + ratio + ratio * ratio / 3.);
}

void checkSector(int& failures) {
    constexpr double radius = planet::planetReferenceRadiusMeters, area = 5.e10;
    for (double height : {-40'000., -0.125, -1.e-14, 1.e-14, 0.125, 40'000.}) {
        const double mass = massChange(area, radius, height);
        // Allow forward expansion and inverse rounding even far below one radius unit in the last place.
        requireSimulationNear(failures, std::format("Sector mass change {} kg", mass).c_str(),
                              planet::surfaceHeightMeters(radius, area, density, mass).value(), height,
                              8. * std::numeric_limits<double>::epsilon() * std::abs(height), "m");
    }
    requireSimulationCondition(failures, planet::surfaceHeightMeters(radius, area, density, 0.) == 0.,
                               "No mass change gives exact zero");
    requireSimulationCondition(failures,
                               !planet::surfaceHeightMeters(radius, area, density, -density * area * radius) &&
                                   !planet::surfaceHeightMeters(radius, 0., density, 1.) &&
                                   !planet::surfaceHeightMeters(radius, area, -1., 1.),
                               "Reject negative final sector volume, missing area and negative density");
}

// Crameri et al. (2012), Case 1 geometry and mantle viscosity, with the
// homogeneous half-space rate (10). Figure 2 includes a stiff lid.
void checkCosine(int& failures, unsigned width) {
    constexpr double wavelength = 2.8e6, amplitude = 700.;
    constexpr double relaxation = 4. * std::numbers::pi * viscosity / (density * gravity * wavelength);
    const double radius = width * wavelength / (2. * std::numbers::pi);
    const std::array radii{0.5 * radius, 0.75 * radius, 0.9 * radius, 0.98 * radius, radius, 1.2 * radius};
    const auto grid = world::buildWorldGrid(width, radii, radius);
    auto state = surfaceCase(*grid);
    const auto peak = width * width / 2;
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const auto direction = grid->cellDirections[cell];
        state.heights[cell] = amplitude * std::cos(width * std::atan2(direction.coordinateY, direction.coordinateX));
    }
    // One relaxation time. Resolve the decay with 16 increments below the stability bound.
    for (unsigned step = 0; step < 16; ++step) {
        if (!measure(state, relaxation / 16.)) {
            requireSimulationCondition(failures, false, "Cosine relaxation accepted");
            return;
        }
        for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
            const double area = grid->cellAreasSquareMeters[cell];
            const double mass = massChange(area, radius, state.heights[cell]) + state.changes[cell];
            state.heights[cell] = planet::surfaceHeightMeters(radius, area, density, mass).value();
        }
    }
    // Latitude distortion across the central patch is quadratic in the sample angle.
    const double angle = std::numbers::pi / (2. * width);
    requireSimulationNear(failures, std::format("Width {}, cosine at {} s", width, relaxation).c_str(),
                          state.heights[peak], amplitude / std::numbers::e, amplitude * angle * angle, "m");
}

void checkUplift(int& failures) {
    const auto grid = world::buildWorldGrid(15, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    const auto count = grid->totalCellCount;
    const auto center = grid->panelWidth * grid->panelWidth / 2;
    const auto radius = grid->planetRadiusMeters;
    const double waveNumber = grid->panelWidth / radius;
    constexpr double acceleration = gravity * 100. / density; // Crameri Case 2 density contrast
    const double relaxation = 2. * viscosity * waveNumber / (density * gravity);
    // Independent midpoint quadrature of the load work through the layer below the top.
    const auto support = [&](unsigned samples) {
        const double spacing = (grid->sphericalRadiiMeters[3] - grid->sphericalRadiiMeters[2]) / samples;
        double sum = 0.;
        for (unsigned sample = 0; sample < samples; ++sample) {
            const double depth = radius - grid->sphericalRadiiMeters[3] + (sample + 0.5) * spacing;
            sum += (1. + waveNumber * depth) * std::exp(-waveNumber * depth);
        }
        return sum * spacing * acceleration / gravity;
    };
    const double expected = support(4096);
    requireSimulationNear(failures, "Convergence of the 100 kg/m³ load", support(2048), expected, 1.e-4, "m");
    // All four sides of a central panel square subtend 2 atan(sin(a))
    // and span a perpendicular chord of 2 sin(a) at half-angle a.
    const double halfAngle = std::numbers::pi / (4. * grid->panelWidth);
    const double projection = std::sin(halfAngle);
    const double side = 2. * halfAngle * radius;
    const double massPerMeter = 2. * density * side * side * std::atan(projection) / projection;
    auto& buoyancy = state.responses[2 * count + center].buoyancyMetersPerSecondSquared;
    // With only the top stocks mobile, compare both sides of the
    // gravity timescale and the viscous branch using the same body force.
    buoyancy = acceleration;
    const double gravityTime = 1. / std::sqrt(gravity * waveNumber);
    const double crossover = density * gravity * gravityTime / (2. * waveNumber);
    for (double contrast : {0.5, 1., 2.}) {
        for (auto& response : std::span{state.responses}.last(count)) {
            response.dynamicViscosityPascalSeconds = crossover * contrast;
        }
        requireSimulationCondition(failures, measure(state, 0.01 * gravityTime), "Molten load accepted");
        const double decay = 1. - std::exp(-0.01 / std::max(contrast, 1.));
        requireSimulationNear(failures, std::format("Viscosity {} Pa s", crossover * contrast).c_str(),
                              state.changes[center] / (massPerMeter * decay), expected, 1.e-4, "m");
    }
    for (auto& response : std::span{state.responses}.last(count)) {
        response.dynamicViscosityPascalSeconds = viscosity;
    }
    for (double sign : {1., -1.}) {
        buoyancy = sign * acceleration;
        requireSimulationCondition(failures, measure(state, 0.01 * relaxation), "Subsurface load accepted");
        requireSimulationNear(failures, "Support inferred from signed mass received",
                              state.changes[center] / (massPerMeter * (1. - std::exp(-0.01))), sign * expected, 1.e-4,
                              "m");
    }
    buoyancy = acceleration;
    requireSimulationCondition(failures, measure(state, 0.01 * relaxation), "Light column uplift");
    for (unsigned cell = 0; cell < count; ++cell) {
        state.heights[cell] =
            planet::surfaceHeightMeters(radius, grid->cellAreasSquareMeters[cell], density, state.changes[cell])
                .value();
    }
    buoyancy = 0.;
    requireSimulationCondition(
        failures, state.heights[center] > 0. && measure(state, 0.01 * relaxation) && state.changes[center] < 0.,
        "Removing the light anomaly reverses the transfer at the uplifted peak");
}

void checkPanels(int& failures, unsigned width) {
    const auto grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    const auto axis = world::normalizeVector({2., -1., 3.});
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const double projection = world::computeDotProduct(grid->cellDirections[cell], axis);
        state.heights[cell] = projection * projection - 1. / 3.;
    }
    requireSimulationCondition(failures, measure(state, 1.e100), "Long interval on tilted degree two harmonic");
    // The negative unit-sphere Laplacian is six times this field.
    const double scale = std::numbers::pi / (2. * width);
    double maximum = 0., squares = 0.;
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const double expected = -6. * scale * scale / 16. * density * grid->cellAreasSquareMeters[cell];
        const double error = state.changes[cell] / expected - state.heights[cell];
        maximum = std::max(maximum, std::abs(error));
        squares += error * error;
    }
    // One-sided corner interpolation loses one order after divergence.
    requireSimulationNear(failures, "Tilted harmonic including panel corners", maximum, 0., scale, "of amplitude");
    requireSimulationNear(failures, "Tilted harmonic across panels", std::sqrt(squares / grid->totalCellCount), 0.,
                          scale * scale, "of amplitude");
}

void checkLimits(int& failures) {
    const auto grid = world::buildWorldGrid(8, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    std::ranges::fill(state.heights, 7.);
    std::ranges::fill(state.requests, 1.);
    const auto atRest = [&](double seconds) {
        return measure(state, seconds) && std::ranges::all_of(state.requests, [](double mass) {
                   return mass == 0.;
               });
    };
    requireSimulationCondition(failures, atRest(1.e100), "Level unforced surface stays at rest");
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        state.heights[cell] = (cell + cell / grid->panelWidth) % 2 ? 40000. : -40000.;
        state.responses[3 * grid->totalCellCount + cell].dynamicViscosityPascalSeconds = 1.e-10;
    }
    requireSimulationCondition(failures, atRest(0.), "Zero duration transfers nothing");
    requireSimulationCondition(failures, measure(state, 1.e100), "Very long molten step");
    double total = 0., absolute = 0.;
    bool bounded = true;
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const double original =
            massChange(grid->cellAreasSquareMeters[cell], grid->planetRadiusMeters, state.heights[cell]);
        const double fraction = -state.changes[cell] / original;
        bounded &= fraction >= 0. && fraction <= 1. + 1.e-14;
        total += state.changes[cell];
        absolute += std::abs(state.changes[cell]);
    }
    requireSimulationCondition(failures, bounded && absolute > 0., "Four simultaneous sides cannot reverse a peak");
    requireSimulationNear(failures, "All paired changes, allowing one rounding per addition", total, 0.,
                          absolute * grid->totalCellCount * std::numeric_limits<double>::epsilon(), "kg");
    state.responses.front().buoyancyMetersPerSecondSquared = std::numeric_limits<double>::infinity();
    requireSimulationCondition(failures, !measure(state, 1.), "Reject nonfinite body force");
    state.responses.front().buoyancyMetersPerSecondSquared = 0.;
    state.responses.back().dynamicViscosityPascalSeconds = 0.;
    requireSimulationCondition(failures, !measure(state, 1.), "Reject zero viscosity");
    state.responses.back().dynamicViscosityPascalSeconds = viscosity;
    state.edges.back().secondSide ^= 1u;
    requireSimulationCondition(failures, !measure(state, 1.), "Reject nonreciprocal side");
    state.edges.back() = state.edges.front();
    requireSimulationCondition(failures, !measure(state, 1.), "Reject repeated edge");
}

} // namespace

int runFreeSurfaceTests() {
    int failures = 0;
    checkSector(failures);
    checkCosine(failures, 15);
    checkCosine(failures, 31);
    checkUplift(failures);
    checkPanels(failures, 16);
    checkPanels(failures, 32);
    checkLimits(failures);
    return failures;
}

} // namespace derivean::simulation::test
