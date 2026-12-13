// 485 lines. One shared sector and edge fixture checks the load, relaxation, seams and simultaneous bounds.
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
    std::vector<double> mobility;
    std::vector<planet::SurfaceExchange> columns;
    std::vector<double> changes;
};

SurfaceCase surfaceCase(const world::WorldGrid& grid) {
    const auto count = grid.totalCellCount;
    SurfaceCase state{grid,
                      {},
                      std::vector<planet::MantleResponse>(4 * count, {density, 0., viscosity}),
                      std::vector<double>(count),
                      std::vector<double>(2 * count),
                      std::vector<double>(2 * count),
                      std::vector<planet::SurfaceExchange>(count),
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

bool request(SurfaceCase& state, double seconds) {
    return planet::requestSurfaceTransfer(state.grid, state.edges, state.responses, state.heights, density, gravity,
                                          seconds, state.requests, state.mobility, state.columns);
}

bool limit(SurfaceCase& state) {
    return planet::limitSurfaceTransfer(state.grid, state.edges, state.heights, density, state.columns, state.requests);
}

bool measure(SurfaceCase& state, double seconds) {
    if (!request(state, seconds) || !limit(state)) {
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

// A unit impulse has two orthogonal unit differences at the centre.
// Each of its four neighbours has only one, in two of four pairs.
// The projected centre spacing is R sin(pi / (2 W)) at both ends.
double centralImpulseWaveNumber(const world::WorldGrid& grid) {
    const auto center = grid.panelWidth * grid.panelWidth / 2;
    const double ratio = grid.cellAreasSquareMeters[center + 1] / grid.cellAreasSquareMeters[center];
    return std::sqrt(2. * (1. + ratio)) /
           (grid.planetRadiusMeters * std::sin(std::numbers::pi / (2. * grid.panelWidth)));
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
    const double loadWaveNumber = centralImpulseWaveNumber(*grid);
    // Independent midpoint quadrature of the load work through the layer below the top.
    const auto support = [&](unsigned samples) {
        const double spacing = (grid->sphericalRadiiMeters[3] - grid->sphericalRadiiMeters[2]) / samples;
        double sum = 0.;
        for (unsigned sample = 0; sample < samples; ++sample) {
            const double depth = radius - grid->sphericalRadiiMeters[3] + (sample + 0.5) * spacing;
            sum += (1. + loadWaveNumber * depth) * std::exp(-loadWaveNumber * depth);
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
    // With a homogeneous half-space, compare both sides of the gravity
    // timescale and the viscous branch using the same body force.
    buoyancy = acceleration;
    const double gravityTime = 1. / std::sqrt(gravity * waveNumber);
    const double crossover = density * gravity * gravityTime / (2. * waveNumber);
    for (double contrast : {0.5, 1., 2.}) {
        for (auto& response : std::span{state.responses}.last(2 * count)) {
            response.dynamicViscosityPascalSeconds = crossover * contrast;
        }
        requireSimulationCondition(failures, measure(state, 0.01 * gravityTime), "Molten load accepted");
        const double decay = 1. - std::exp(-0.01 / std::max(contrast, 1.));
        requireSimulationNear(failures, std::format("Viscosity {} Pa s", crossover * contrast).c_str(),
                              state.changes[center] / (massPerMeter * decay), expected, 1.e-4, "m");
    }
    for (auto& response : std::span{state.responses}.last(2 * count)) {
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

void checkLayerSupport(int& failures) {
    constexpr unsigned width = 7;
    const auto grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    const auto count = grid->totalCellCount;
    const auto center = width * width / 2;
    const auto& radii = grid->sphericalRadiiMeters;
    // The constant and unloaded layers have k = 0. No pressure drop
    // remains even though each column has nonzero vertical support.
    for (unsigned cell = 0; cell < count; ++cell) {
        state.responses[cell].buoyancyMetersPerSecondSquared = 0.001;
        state.responses[3 * count + cell].buoyancyMetersPerSecondSquared = -0.002;
    }
    const double uniform = (0.001 * (radii[1] - radii[0]) - 0.002 * (radii[4] - radii[3])) / gravity;
    const auto stationary = [](double mass) {
        return mass == 0.;
    };
    requireSimulationCondition(failures, request(state, 1.e10) && std::ranges::all_of(state.requests, stationary),
                               "Uniform buoyancy leaves every wall stationary");
    // Impose a different horizontal scale only in the second layer.
    // For the impulse use the primitive at both endpoints, away from k = 0.
    state.responses[count + center].buoyancyMetersPerSecondSquared = 0.003;
    const double waveNumber = centralImpulseWaveNumber(*grid);
    const auto remaining = [&](double radius) {
        const double depth = (grid->planetRadiusMeters - radius) * waveNumber;
        return (2. + depth) / (std::exp(depth) * waveNumber);
    };
    const double extra = 0.003 * (remaining(radii[2]) - remaining(radii[1])) / gravity;
    requireSimulationCondition(failures, request(state, 1.e10), "Accept independent layer wave numbers");
    // Allow geometry and exponential rounding through the endpoint difference.
    const double tolerance = 32. * std::numeric_limits<double>::epsilon() * (uniform + extra);
    requireSimulationNear(failures, "Three loads at centre", -state.columns[center].excessHeadMeters, uniform + extra,
                          tolerance, "m");
    requireSimulationNear(failures, "Unforced neighbour in second layer", -state.columns[center + 1].excessHeadMeters,
                          uniform, tolerance, "m");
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

std::size_t edgeIndex(const SurfaceCase& state, unsigned first, unsigned second) {
    return std::ranges::find_if(state.edges,
                                [&](const auto& edge) {
                                    return edge.first == first && edge.second == second;
                                }) -
           state.edges.begin();
}

void checkMobility(int& failures) {
    constexpr unsigned width = 5;
    const auto grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    // Across +X to +Z at the middle of the seam. The two panel axes turn by a quarter turn.
    const auto first = world::surfaceIndex(width, 0, width / 2, width - 1);
    const auto second = world::surfaceIndex(width, 4, width - 1, width / 2);
    const auto index = edgeIndex(state, first, second);
    if (index == state.edges.size()) {
        requireSimulationCondition(failures, false, "Rotated seam joins +X and +Z");
        return;
    }
    for (unsigned layer : {2u, 3u}) {
        state.responses[layer * grid->totalCellCount + second].dynamicViscosityPascalSeconds = 3. * viscosity;
    }
    // Endpoints are proportional to (1, ±tan(a), 1). The centres lie a on either side of the seam.
    const double halfAngle = std::numbers::pi / (4. * width);
    const double widthToDistance = std::atan(std::tan(halfAngle) / std::sqrt(2.)) / std::sin(halfAngle);
    const double wavelength = 2. * std::numbers::pi * grid->planetRadiusMeters / width;
    const double massPerMeter = density * wavelength * wavelength / 16. * widthToDistance;
    const double relaxation = 4. * std::numbers::pi * (2. * viscosity) / (density * gravity * wavelength);
    const double shortInterval = relaxation * std::log(16. / 15.);
    // Allow rounding of the independent angular geometry, logarithm and exponential.
    constexpr double relativeTolerance = 32. * std::numeric_limits<double>::epsilon();
    for (double seconds : {0., shortInterval, relaxation}) {
        // At log(16/15) relaxation times the remaining amplitude is 15/16.
        // At one relaxation time the numerical bound already applies.
        const double fraction = seconds == shortInterval ? 1. / 32. : 1. / 16.;
        const double response = seconds == 0. ? 0.5 / relaxation : fraction / seconds;
        const double expected = massPerMeter * response / gravity;
        for (double drop : {-10., 0., 10.}) {
            state.heights[first] = drop;
            state.columns[first] = {99., 10., 20., 30., 40., 0., 0.};
            if (!request(state, seconds)) {
                requireSimulationCondition(failures, false, "Accept seam pressure request");
                return;
            }
            const auto& column = state.columns[first];
            requireSimulationCondition(failures,
                                       column.excessHeadMeters == drop && column.maximumFallMeters == 0. &&
                                           column.maximumRiseMeters == 0. && column.incomingKilograms == 0. &&
                                           column.outgoingKilograms == 0. && column.incomingFraction == 1. &&
                                           column.outgoingFraction == 1.,
                                       "Pressure preparation resets all bounds and demands");
            const auto inputs = std::format("+X to +Z, {} s, {} J/kg", seconds, drop * gravity);
            requireSimulationNear(failures, inputs.c_str(), state.mobility[index], expected,
                                  expected * relativeTolerance, "kg s/m²");
            const double mass = state.requests[index];
            if (seconds == 0. || drop == 0.) {
                requireSimulationCondition(failures, mass == 0. && std::signbit(mass) == std::signbit(drop),
                                           inputs.c_str());
            } else {
                const double expectedMass = massPerMeter * drop * fraction;
                requireSimulationNear(failures, inputs.c_str(), mass, expectedMass,
                                      std::abs(expectedMass) * relativeTolerance, "kg");
            }
        }
    }
}

void checkCorrection(int& failures) {
    const auto grid = world::buildWorldGrid(5, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    const auto center = grid->panelWidth * grid->panelWidth / 2;
    const auto neighbors = world::surfaceNeighbors(*grid, center);
    const auto west = edgeIndex(state, neighbors[0], center);
    const auto east = edgeIndex(state, center, neighbors[1]);
    const auto north = edgeIndex(state, center, neighbors[3]);
    state.heights[neighbors[0]] = -8.;
    state.heights[neighbors[1]] = 2.;
    state.heights[neighbors[3]] = 8.;
    state.heights[world::surfaceNeighbors(*grid, neighbors[1])[1]] = 20.;
    if (!request(state, 1.) || !(state.requests.at(east) < 0.)) {
        requireSimulationCondition(failures, false, "Opening pressure drives the east edge toward the centre");
        return;
    }
    // A reaction reverses the east edge. Two outflows now share a four-metre fall.
    // The north inflow competes separately and cannot replenish that budget.
    const double capacity = -massChange(grid->cellAreasSquareMeters[center], grid->planetRadiusMeters, -4.);
    std::ranges::fill(state.requests, 0.);
    state.requests.at(west) = -3. * capacity;
    state.requests.at(east) = capacity;
    state.requests.at(north) = -0.5 * capacity;
    auto& easternColumn = state.columns[neighbors[1]];
    easternColumn.dynamicSupportMeters = -2.75;
    easternColumn.upperSupportMeters = 1.25;
    requireSimulationCondition(failures, limit(state), "Accept simultaneous corrected demands");
    // The independent cubic expansion and the integrated sector round differently.
    const double tolerance = 8. * std::numeric_limits<double>::epsilon() * capacity;
    requireSimulationNear(failures, "Three shares toward west", state.requests[west], -0.75 * capacity, tolerance,
                          "kg");
    requireSimulationNear(failures, "Reversed east edge", state.requests[east], 0.25 * capacity, tolerance, "kg");
    requireSimulationNear(failures, "Independent northern inflow", state.requests[north], -0.5 * capacity, tolerance,
                          "kg");
    std::ranges::fill(state.requests, 0.);
    state.requests[east] = 0.125 * capacity;
    requireSimulationCondition(failures,
                               limit(state) && state.requests[east] == 0.125 * capacity &&
                                   state.columns[center].incomingKilograms == 0.,
                               "Retry starts with unused pressure bounds");
    requireSimulationCondition(failures,
                               easternColumn.excessHeadMeters == 2. && easternColumn.dynamicSupportMeters == -2.75 &&
                                   easternColumn.upperSupportMeters == 1.25,
                               "Both passes preserve the opening head and both signed support readings");
    std::ranges::fill(state.heights, 0.);
    requireSimulationCondition(failures, request(state, 1.), "Prepare zero pressure");
    state.requests[east] = 1.;
    requireSimulationCondition(failures, limit(state) && state.requests[east] == 0., "No height budget at equal heads");
}

void checkInvalidInputs(int& failures) {
    const auto grid = world::buildWorldGrid(3, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    const auto invalid = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !request(state, -1.) && !request(state, invalid), "Reject invalid duration");
    const auto prepare = [&](std::span<double> mobility) {
        return planet::requestSurfaceTransfer(*grid, state.edges, state.responses, state.heights, density, gravity, 1.,
                                              state.requests, mobility, state.columns);
    };
    requireSimulationCondition(failures, !prepare(state.requests) && !prepare(std::span{state.mobility}.subspan(1)),
                               "Reject aliased mass and mobility or missing mobility");
    requireSimulationCondition(failures, request(state, 1.), "Prepare valid limit inputs");
    state.requests.back() = invalid;
    requireSimulationCondition(failures, !limit(state), "Reject nonfinite correction before accumulating demands");
    state.requests.back() = 0.;
    state.columns.back().excessHeadMeters = invalid;
    requireSimulationCondition(failures, !limit(state), "Reject nonfinite opening head");
    state.columns.back().excessHeadMeters = 0.;
    for (double height : {grid->sphericalRadiiMeters[3] - grid->planetRadiusMeters,
                          grid->outerRadiusMeters - grid->planetRadiusMeters, invalid}) {
        state.heights.back() = height;
        requireSimulationCondition(failures, !request(state, 1.) && !limit(state),
                                   "Reject invalid height in either pass");
    }
    state.heights.back() = 0.;
    state.edges.back().second = grid->totalCellCount;
    requireSimulationCondition(failures, !limit(state) && !request(state, 1.), "Reject out-of-grid endpoint");
    state.edges.back().second = grid->totalCellCount - 1;
    state.columns.pop_back();
    requireSimulationCondition(failures, !limit(state) && !request(state, 1.), "Reject missing column");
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
        for (unsigned layer : {2u, 3u}) {
            state.responses[layer * grid->totalCellCount + cell].dynamicViscosityPascalSeconds = 1.e-10;
        }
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
    requireSimulationCondition(failures, !limit(state) && !request(state, 1.), "Reject nonreciprocal side");
    state.edges.back() = state.edges.front();
    requireSimulationCondition(failures, !limit(state) && !request(state, 1.), "Reject repeated edge");
}

} // namespace

int runFreeSurfaceTests() {
    int failures = 0;
    checkSector(failures);
    checkCosine(failures, 15);
    checkCosine(failures, 31);
    checkUplift(failures);
    checkLayerSupport(failures);
    checkPanels(failures, 16);
    checkPanels(failures, 32);
    checkMobility(failures);
    checkCorrection(failures);
    checkInvalidInputs(failures);
    checkLimits(failures);
    return failures;
}

} // namespace derivean::simulation::test
