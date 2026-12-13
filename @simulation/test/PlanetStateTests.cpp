#include "LiquidBoundary.hpp"
#include "SimulationTestSupport.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "gravity/fn/GravityAt.hpp"
#include "insolation/fn/ProjectedSunlitSolidAngle.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "planet/fn/PlanetState.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-grid/constant/Resolution.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <limits>
#include <numbers>
#include <numeric>
#include <string>
#include <string_view>

namespace derivean::simulation::test {

namespace {
void checkGeometry(int& failures, const planet::PlanetState& state) {
    const auto& grid = *state.grid;
    const auto& inventory = *state.materials->inventory;
    const auto& radii = grid.sphericalRadiiMeters;
    requireSimulationCondition(
        failures,
        inventory.grid == state.grid && grid.panelWidth == world::planetPanelWidth &&
            grid.totalCellCount == world::planetSurfaceCellCount &&
            grid.planetRadiusMeters == planet::planetReferenceRadiusMeters && !radii.empty() && radii.front() > 0. &&
            radii.front() < grid.planetRadiusMeters && std::ranges::contains(radii, grid.planetRadiusMeters) &&
            std::ranges::adjacent_find(radii, std::greater_equal{}) == radii.end() &&
            radii.back() == grid.outerRadiusMeters && grid.outerRadiusMeters > grid.planetRadiusMeters,
        "A single grid spans the reference surface with strictly increasing radii");
    // A cut belongs to the greater radial coordinate. A centimetre clears the
    // projection tolerance by more than five orders of magnitude.
    const auto checkDepth = [&](double depthMeters, std::string_view expected) {
        const auto sample =
            world::sampleVolume(grid, inventory.partition, grid.cellDirections.at(2681), depthMeters).value();
        const auto view = world::materialAt(inventory, sample.address);
        const bool matches = expected.empty() ? view.state == world::MaterialState::Empty && view.portions.empty()
                                              : view.state == world::MaterialState::Single &&
                                                    world::definitionAt(view, 0).identity.name == expected;
        const auto description = "Cell 2681 at depth " + std::to_string(depthMeters) + " m expects " +
                                 (expected.empty() ? "empty space" : std::string{expected});
        requireSimulationCondition(failures, matches && sample.volumeCubicMeters > 0., description.c_str());
    };
    checkDepth(grid.planetRadiusMeters - grid.outerRadiusMeters, {});
    checkDepth(-0.01, {});
    checkDepth(0., {});
    checkDepth(0.01, "silicate");
    checkDepth(1'592'750.01, "silicate");
    checkDepth(2'890'999.99, "silicate");
    checkDepth(2'891'000., "silicate");
    checkDepth(2'891'000.01, "metal");
    checkDepth(6'371'000., "metal");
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
    requireSimulationCondition(
        failures,
        next && next->grid == initial.grid && next->materials != initial.materials &&
            next->materials->inventory != initial.materials->inventory &&
            next->materials->hydrostaticProfile == initial.materials->hydrostaticProfile &&
            initial.materials->contacts && next->materials->contacts == initial.materials->contacts &&
            next->thermal.budget.emitted > next->thermal.budget.absorbed &&
            next->thermal.budget.radiogenic > planet::ThermalAmount{} &&
            initial.thermal.budget == planet::ThermalBudget{} &&
            next->incidentSolarIrradianceWattsPerSquareMeter != initial.incidentSolarIrradianceWattsPerSquareMeter &&
            time::areSimulationClocksEqual(next->clock, {1.0}) && progress.fraction.load() == 1.0,
        "A tick updates heat and sunlight on the shared grid without changing the prior snapshot");
    auto invalid = initial;
    invalid.materials = std::make_shared<const planet::PlanetMaterials>();
    requireSimulationCondition(failures, !planet::advancePlanet(invalid, {1.0}),
                               "A missing inventory rejects the candidate");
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
    requireSimulationCondition(failures,
                               (!time::areSimulationClocksEqual(start.clock, {}) || !start.incidentSolarEnergy) &&
                                   energy.durationSeconds == seconds,
                               "Only the new interval has an energy budget");
}
} // namespace

int runPlanetStateTests() {
    int failures = 0;
    const auto initial = planet::initializePlanet();
    const auto alternate = planet::initializePlanet({.seed = 47});
    if (!initial || !alternate) {
        requireSimulationCondition(failures, false, "Both reference planets must build on the native grid");
        return failures;
    }
    requireSimulationCondition(failures,
                               initial->configuration.seed == 42 && alternate->configuration.seed == 47 &&
                                   initial->grid->sphericalRadiiMeters == alternate->grid->sphericalRadiiMeters &&
                                   initial->grid->cellAreasSquareMeters == alternate->grid->cellAreasSquareMeters &&
                                   initial->incidentSolarIrradianceWattsPerSquareMeter ==
                                       alternate->incidentSolarIrradianceWattsPerSquareMeter,
                               "The seed identifies a run and leaves the reference geometry and sky unchanged");
    // Decimal evaluation for the motion worker's fixed reference mass and radius.
    // Allow four binary64 spacings for input rounding, two products and one division.
    const double surfaceGravity = gravity::gravityAt(initial->grid->planetRadiusMeters,
                                                     astronomy::makeInitialOrbitConfiguration().earthMassKilograms);
    requireSimulationNear(failures, "Player gravity at 6371000 m with 5.9722e24 kg", surfaceGravity, 9.820302293385645,
                          8.e-15, "m/s²");
    auto mismatched = *initial;
    mismatched.grid = alternate->grid;
    requireSimulationCondition(failures, !planet::advancePlanet(mismatched, {1.0}),
                               "Reject a different grid even when the geometry is identical");
    for (const auto* state : {&*initial, &*alternate}) {
        checkGeometry(failures, *state);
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
    // Place a hot fixture on the final interval boundary. Exercise one
    // complete step across the last partial second without a full history.
    auto fixture = *alternate;
    const auto horizon = chronology::planetGenerationEnd;
    const double interval = planet::thermalIntervalSeconds(horizon);
    fixture.clock = {std::floor(horizon.epochSeconds / interval) * interval};
    fixture.thermal.anchor = fixture.clock;
    setLiquidBoundary(fixture);
    const auto prepared = planet::evaluatePlanet(fixture)
                              ? planet::advancePlanet(fixture, time::advanceSimulationClock(horizon, -0.25))
                              : std::nullopt;
    if (!prepared) {
        requireSimulationCondition(failures, false, "Cannot prepare the last quarter second of generation");
        return failures;
    }
    const auto& before = *prepared;
    const auto end = planet::advancePlanet(before, chronology::planetGenerationEnd);
    requireSimulationCondition(failures,
                               end && end->grid == before.grid && end->materials != before.materials &&
                                   end->thermal.appliedEnergyCounts.empty() &&
                                   time::areSimulationClocksEqual(initial->clock, {}) &&
                                   time::areSimulationClocksEqual(end->clock, chronology::planetGenerationEnd),
                               "Read-only origin, one shared grid, exact generation boundary");
    if (end) {
        const auto first = planet::advancePlanet(*end, time::advanceSimulationClock(end->clock, 1.0 / 128));
        const auto target = time::advanceSimulationClock(end->clock, 0.125);
        const auto combined = first ? planet::advancePlanet(*first, target) : std::nullopt;
        const auto direct = planet::advancePlanet(before, target);
        requireSimulationCondition(
            failures,
            combined && direct && direct->materials != before.materials &&
                combined->thermal.budget == direct->thermal.budget &&
                combined->thermal.appliedEnergyCounts == direct->thermal.appliedEnergyCounts &&
                !direct->thermal.appliedEnergyCounts.empty() &&
                time::areSimulationClocksEqual(combined->clock, direct->clock) &&
                combined->incidentSolarIrradianceWattsPerSquareMeter ==
                    direct->incidentSolarIrradianceWattsPerSquareMeter,
            "Subsecond observations preserve exact thermal counts and irradiance at a geological epoch");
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
