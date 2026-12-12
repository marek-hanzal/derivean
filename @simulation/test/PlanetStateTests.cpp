#include "SimulationTestSupport.hpp"
#include "insolation/fn/ProjectedSunlitSolidAngle.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet/fn/PlanetState.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>

namespace derivean::simulation::test {

namespace {
void checkIncidentPower(int& failures, const planet::PlanetState& state) {
    const auto& flux = state.incidentSolarIrradianceWattsPerSquareMeter;
    const auto& areas = state.grid->cellAreasSquareMeters;
    requireSimulationCondition(failures, flux.size() == areas.size(), "One irradiance for each native cell");
    if (flux.size() != areas.size()) {
        return;
    }
    const auto& sky = state.astronomy.planet;
    const double normalFlux =
        astronomy::solarIrradianceAtDistance(sky.referenceSolarIrradianceWattsPerSquareMeter, sky.sunDistanceMeters);
    requireSimulationCondition(failures,
                               std::ranges::all_of(flux,
                                                   [normalFlux](double value) {
                                                       return value >= 0.0 && value <= normalFlux;
                                                   }),
                               "Night and day stay within the physical beam limits");
    // Check the whole-polygon fast path against the original clipped arc
    // integral at every cell, including the two sides of the terminator.
    double maximumDifference = 0.0;
    for (std::size_t cell = 0; cell < areas.size(); ++cell) {
        const auto polygon =
            std::span(state.grid->cellPolygonCornerDirections[cell]).first(state.grid->cellPolygonVertexCounts[cell]);
        const double projection = insolation::projectedSunlitSolidAngle(polygon, sky.sunDirectionUnit);
        const double radius = state.grid->planetRadiusMeters;
        const double reference = normalFlux * radius * radius * projection / areas[cell];
        maximumDifference = std::max(maximumDifference, std::abs(flux[cell] - reference));
    }
    requireSimulationNear(failures, "Full-cell normal integral matches clipped geometry", maximumDifference, 0.0,
                          normalFlux * 1.0e-11, "W/m²");
    const double powerWatts = std::inner_product(flux.begin(), flux.end(), areas.begin(), 0.0);
    const double expectedWatts =
        normalFlux * std::numbers::pi * state.grid->planetRadiusMeters * state.grid->planetRadiusMeters;
    requireSimulationNear(failures, "Sum of cell powers equals projected disk power", powerWatts, expectedWatts,
                          expectedWatts * 1.0e-11, "W");
}

void checkIncidentEnergy(int& failures, const planet::PlanetState& start) {
    constexpr double seconds = 8.0;
    const auto end = planet::advancePlanet(start, time::advanceSimulationClock(start.clock, seconds));
    const auto& areas = start.grid->cellAreasSquareMeters;
    if (!end || !end->incidentSolarEnergy || end->incidentSolarEnergy->joulesPerSquareMeter.size() != areas.size()) {
        requireSimulationCondition(failures, false, "Missing interval energy on the native grid");
        return;
    }
    const auto& energy = *end->incidentSolarEnergy;
    const auto beam = [](const auto& sky) {
        return astronomy::solarIrradianceAtDistance(sky.referenceSolarIrradianceWattsPerSquareMeter,
                                                    sky.sunDistanceMeters);
    };
    // Orbital curvature of the normal flux over eight seconds is negligible
    // here. The end-point trapezoid is independent of the cell quadrature.
    const double radius = start.grid->planetRadiusMeters;
    const double expected = std::numbers::pi * radius * radius * seconds *
                            (beam(start.astronomy.planet) + beam(end->astronomy.planet)) / 2.0;
    const double total =
        std::inner_product(energy.joulesPerSquareMeter.begin(), energy.joulesPerSquareMeter.end(), areas.begin(), 0.0);
    requireSimulationNear(failures, "Cell energies close the planetary disk balance", total, expected, expected * 1e-11,
                          "J");
    requireSimulationCondition(failures, !start.incidentSolarEnergy && energy.durationSeconds == seconds,
                               "Only the new interval has an energy budget");
}
} // namespace

int runPlanetStateTests() {
    int failures = 0;
    const auto initial = planet::initializePlanet();
    const auto alternate = planet::initializePlanet({.seed = 73, .subdivisionLevel = 4});
    requireSimulationCondition(failures,
                               initial && initial->grid->totalCellCount == 10242U && alternate &&
                                   alternate->grid->totalCellCount == 2562U && alternate->configuration.seed == 73,
                               "Planet defaults to 10242 cells and accepts 2562 with a separate seed");
    requireSimulationCondition(failures, !planet::initializePlanet({.subdivisionLevel = 6}),
                               "Unsupported grid must fail before building a world");
    if (!initial || !alternate) {
        return failures;
    }
    for (const auto* state : {&*initial, &*alternate}) {
        const auto afterTick = planet::advancePlanet(*state, {1.0});
        requireSimulationCondition(failures,
                                   afterTick && state->materials && afterTick->materials == state->materials &&
                                       !state->materials->magmaOcean.layers.empty() &&
                                       state->materials->magmaOcean.layers.front().cells.size() ==
                                           state->grid->totalCellCount &&
                                       state->materials->atmosphere.columns.size() == state->grid->totalCellCount,
                                   "A time step shares the immutable inventory on the selected grid");
        checkIncidentPower(failures, *state);
        checkIncidentEnergy(failures, *state);
        const auto& areas = state->grid->cellAreasSquareMeters;
        const double total = std::accumulate(areas.begin(), areas.end(), 0.0);
        const double expected =
            4.0 * std::numbers::pi * state->grid->planetRadiusMeters * state->grid->planetRadiusMeters;
        requireSimulationNear(failures, "Sum of Voronoi areas on reference sphere", total, expected, expected * 1.0e-11,
                              "square metres");
    }
    const auto end = planet::advancePlanet(*initial, chronology::planetGenerationEnd);
    requireSimulationCondition(failures,
                               end && end->grid == initial->grid &&
                                   time::areSimulationClocksEqual(initial->clock, {}) &&
                                   time::areSimulationClocksEqual(end->clock, chronology::planetGenerationEnd),
                               "Read-only origin, one shared grid, exact generation boundary");
    if (end) {
        checkIncidentPower(failures, *end);
        checkIncidentEnergy(failures, *end);
        const time::SimulationClock live{end->clock.epochSeconds, 0.25};
        const auto next = planet::advancePlanet(*end, live);
        requireSimulationCondition(
            failures,
            next && time::areSimulationClocksEqual(next->clock, live) &&
                next->astronomy.planet.sunDistanceMeters != end->astronomy.planet.sunDistanceMeters &&
                next->astronomy.planet.wrappedSpinPhaseRadians != end->astronomy.planet.wrappedSpinPhaseRadians,
            "A quarter second changes astronomy even at deep time");
        requireSimulationCondition(failures,
                                   !planet::advancePlanet(*end, {}) && !planet::advancePlanet(*end, end->clock) &&
                                       !planet::advancePlanet(*end, {std::numeric_limits<double>::infinity()}),
                                   "Reject backward, empty and nonfinite increments");
    }
    return failures;
}

} // namespace derivean::simulation::test
