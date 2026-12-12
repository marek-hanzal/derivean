#include "SimulationTestSupport.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "planet/fn/PlanetState.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <limits>
#include <numbers>
#include <numeric>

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
    const double powerWatts = std::inner_product(flux.begin(), flux.end(), areas.begin(), 0.0);
    const double expectedWatts =
        normalFlux * std::numbers::pi * planet::planetReferenceRadiusMeters * planet::planetReferenceRadiusMeters;
    requireSimulationNear(failures, "Sum of cell powers equals projected disk power", powerWatts, expectedWatts,
                          expectedWatts * 1.0e-11, "W");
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
        checkIncidentPower(failures, *state);
        const auto& areas = state->grid->cellAreasSquareMeters;
        const double total = std::accumulate(areas.begin(), areas.end(), 0.0);
        constexpr double expected =
            4.0 * std::numbers::pi * planet::planetReferenceRadiusMeters * planet::planetReferenceRadiusMeters;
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
