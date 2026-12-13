#include "SimulationTestSupport.hpp"
#include "insolation/fn/ProjectedSunlitSolidAngle.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "planet/fn/PlanetState.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <algorithm>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::test {

namespace {
void checkAssembly(int& failures, const planet::PlanetState& state) {
    const auto& grid = *state.grid;
    const auto& materials = *state.materials;
    const auto& layers = materials.magmaOcean.layers;
    const auto& radii = grid.sphericalRadiiMeters;
    bool aligned = !layers.empty() && radii.size() == 2 * layers.size() + 1 &&
                   radii.front() == materials.liquidCore.radiusMeters &&
                   radii[layers.size()] == grid.planetRadiusMeters && radii.back() == grid.outerRadiusMeters &&
                   grid.outerRadiusMeters > grid.planetRadiusMeters &&
                   materials.atmosphere.columns.size() == grid.totalCellCount;
    for (std::size_t depth = 0; aligned && depth < layers.size(); ++depth) {
        const auto& layer = layers[depth];
        const auto outer = layers.size() - depth;
        aligned = layer.cells.size() == grid.totalCellCount && layer.shell.outerRadiusMeters == radii[outer] &&
                  layer.shell.innerRadiusMeters == radii[outer - 1];
    }
    requireSimulationCondition(failures, aligned, "One grid carries the resolved material columns and upper clearance");
}

void checkTick(int& failures, const planet::PlanetState& initial) {
    planet::StepProgress cancelled;
    cancelled.cancelled.store(true);
    const auto rejected = planet::advancePlanet(initial, {1.0}, &cancelled);
    requireSimulationCondition(
        failures, !rejected && cancelled.fraction.load() == 0.0 && time::areSimulationClocksEqual(initial.clock, {}),
        "Cancellation discards the tick and leaves the origin intact");
    planet::StepProgress progress;
    const auto next = planet::advancePlanet(initial, {1.0}, &progress);
    requireSimulationCondition(failures,
                               next && next->grid == initial.grid && next->materials != initial.materials &&
                                   next->materials->magmaOcean.evolved && !initial.materials->magmaOcean.evolved &&
                                   time::areSimulationClocksEqual(next->clock, {1.0}) &&
                                   progress.fraction.load() == 1.0,
                               "A tick advances astronomy and material together");
}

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
        const auto& polygon = state.grid->cellPolygonCornerDirections[cell];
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
    const auto end = planet::evaluatePlanet(start.configuration, start.grid, start.materials,
                                            time::advanceSimulationClock(start.clock, seconds), &start);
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
    requireSimulationCondition(failures,
                               (!time::areSimulationClocksEqual(start.clock, {}) || !start.incidentSolarEnergy) &&
                                   energy.durationSeconds == seconds,
                               "Only the new interval has an energy budget");
}
} // namespace

int runPlanetStateTests() {
    int failures = 0;
    const auto initial = planet::initializePlanet();
    const auto alternate = planet::initializePlanet({.seed = 73});
    if (!initial || !alternate) {
        requireSimulationCondition(failures, false, "Both histories must build on the native grid");
        return failures;
    }
    // The first five candidate paths for 73 cross the dry temperature
    // limits. Preserve the supported first draw on the default history.
    requireSimulationCondition(failures,
                               initial->configuration.seed == 42 && alternate->configuration.seed == 73 &&
                                   initial->materials->preImpact.collisionCandidate == 0 &&
                                   alternate->materials->preImpact.collisionCandidate == 5,
                               "First covered collision for the default seed and seed 73");
    for (const auto* state : {&*initial, &*alternate}) {
        requireSimulationCondition(failures,
                                   state->grid->panelWidth == world::planetPanelWidth &&
                                       state->grid->totalCellCount == world::planetSurfaceCellCount &&
                                       state->grid->transitionIntervals == 21,
                                   "Every seed uses the native panel width and the same central transition");
        checkAssembly(failures, *state);
        checkTick(failures, *state);
        checkIncidentPower(failures, *state);
        checkIncidentEnergy(failures, *state);
        const auto& areas = state->grid->cellAreasSquareMeters;
        const double total = std::accumulate(areas.begin(), areas.end(), 0.0);
        const double expected =
            4.0 * std::numbers::pi * state->grid->planetRadiusMeters * state->grid->planetRadiusMeters;
        requireSimulationNear(failures, "Sum of cell areas on reference sphere", total, expected, expected * 1.0e-11,
                              "square metres");
    }
    // Set up the last quarter second of generation directly. The full
    // lifetime is exercised in the game, outside the CPU test suite.
    auto before = *alternate;
    before.clock = time::advanceSimulationClock(chronology::planetGenerationEnd, -0.25);
    const auto end = planet::advancePlanet(before, chronology::planetGenerationEnd);
    requireSimulationCondition(failures,
                               end && end->grid == before.grid && time::areSimulationClocksEqual(initial->clock, {}) &&
                                   time::areSimulationClocksEqual(end->clock, chronology::planetGenerationEnd),
                               "Read-only origin, one shared grid, exact generation boundary");
    if (end) {
        const auto first = planet::advancePlanet(*end, time::advanceSimulationClock(end->clock, 1.0 / 128));
        const auto target = time::advanceSimulationClock(end->clock, 0.125);
        const auto combined = first ? planet::advancePlanet(*first, target) : std::nullopt;
        const auto direct = planet::advancePlanet(before, target);
        requireSimulationCondition(failures,
                                   combined && direct &&
                                       time::areSimulationClocksEqual(combined->clock, direct->clock) &&
                                       combined->incidentSolarIrradianceWattsPerSquareMeter ==
                                           direct->incidentSolarIrradianceWattsPerSquareMeter,
                                   "Subsecond observations preserve the same irradiance at a geological epoch");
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
