#include "SimulationTestSupport.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "insolation/fn/IncidentSunlight.hpp"
#include "insolation/fn/ProjectedSunlitSolidAngle.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <array>
#include <numbers>

namespace derivean::simulation::test {

namespace {

void checkRotatingOctant(int& failures) {
    // At zero tilt on a circle the Sun sweeps from +X to +Z in the
    // first quarter day. Every normal of this octant faces the beam.
    astronomy::PlanetaryOrbitConfiguration orbit;
    orbit.fixedSolarOrbit = astronomy::SolarOrbitElements{};
    orbit.enableTidalSpinEvolution = false;
    const auto sky = astronomy::evaluatePlanetaryAstronomy(orbit, 0.0);
    const double day = sky.solarDaySeconds;
    const double beam = orbit.presentSolarConstantWattsPerSquareMeter / 1.4;
    // Two intervals per axis put all three coordinate planes on cell faces.
    // Exactly three panel cells tile the positive octant.
    constexpr std::array radii{0.5, 1.0, 1.5};
    const auto grid = world::buildWorldGrid(2, radii, 1.0);
    if (!grid) {
        requireSimulationCondition(failures, false, "Build the three-panel octant");
        return;
    }
    std::optional<insolation::IncidentSolarEnergy> energy;
    const auto integral = [&](double start, double end) {
        if (!insolation::integrateIncidentSunlight(*grid, orbit, {start}, {end}, day, energy) || !energy ||
            energy->joulesPerSquareMeter.size() != grid->totalCellCount) {
            return -1.0;
        }
        double joules = 0.0;
        for (std::size_t cell = 0; cell < grid->totalCellCount; ++cell) {
            const auto& direction = grid->cellDirections[cell];
            if (direction.coordinateX > 0.0 && direction.coordinateY > 0.0 && direction.coordinateZ > 0.0) {
                joules += energy->joulesPerSquareMeter[cell] * grid->cellAreasSquareMeters[cell];
            }
        }
        return joules / (std::numbers::pi / 2.0);
    };

    // Mean normal = (1/2,1/2,1/2), so mean flux during the first
    // quarter is 2S/pi. Over a full rotation each octant gets 1/8
    // of the intercepted energy. Stellar drift here is below 1e-12.
    const double tolerance = beam * day * 1.0e-11;
    requireSimulationNear(failures, "Sun traverses the positive octant", integral(0.0, day / 4.0),
                          beam * day / (2.0 * std::numbers::pi), tolerance, "J/m²");
    planet::StepProgress cancelled;
    cancelled.cancelled.store(true);
    requireSimulationCondition(
        failures,
        !insolation::integrateIncidentSunlight(*grid, orbit, {}, {day}, day, energy, &cancelled) && energy &&
            energy->durationSeconds == day / 4.0,
        "Cancellation at a quadrature panel leaves the previous interval untouched");
    const double fullDay = integral(0.0, day);
    requireSimulationNear(failures, "Full solar day includes the night", fullDay, beam * day / 4.0, tolerance, "J/m²");
    double partitioned = 0.0;
    for (int step = 0; step < 100; ++step) {
        partitioned += integral(day * (step / 100.0), day * ((step + 1) / 100.0));
    }
    requireSimulationNear(failures, "One continuous day and 100 steps agree", partitioned, fullDay, tolerance, "J/m²");
    requireSimulationCondition(failures, integral(0.55 * day, 0.70 * day) == 0.0,
                               "An interval in darkness has a measured zero");
    requireSimulationCondition(
        failures, insolation::integrateIncidentSunlight(*grid, orbit, {}, {day, 0.001}, day, energy) && !energy,
        "An unsupported interval clears the prior energy");
    requireSimulationCondition(failures, !insolation::integrateIncidentSunlight(*grid, orbit, {1.0}, {}, day, energy),
                               "A backwards interval is an error");
}

} // namespace

int runInsolationTests() {
    using namespace math;
    int failures = 0;
    checkRotatingOctant(failures);
    constexpr double quarterDisk = std::numbers::pi / 4.0;
    constexpr std::array octant{Vector3Double{1, 0, 0}, Vector3Double{0, 1, 0}, Vector3Double{0, 0, 1}};
    const auto projected = [&](const Vector3Double& sun) {
        return insolation::projectedSunlitSolidAngle(octant, normalizeVector(sun));
    };
    requireSimulationNear(failures, "Octant projects to a quarter disk with an edge on the horizon",
                          projected({0, 0, 1}), quarterDisk, 1.0e-14, "sr");
    requireSimulationCondition(failures, projected({0, 0, -1}) == 0.0 && projected({-1, -1, -1}) == 0.0,
                               "Night has zero flux even on a grazing edge");
    requireSimulationNear(failures, "Fully illuminated octant", projected({1, 1, 1}), quarterDisk * std::numbers::sqrt3,
                          1.0e-14, "sr");
    // Integrate cos(longitude + pi/4) from 0 to pi/4 and cos²(latitude) from 0 to pi/2.
    requireSimulationNear(failures, "Terminator through one vertex and the cell center", projected({1, -1, 0}),
                          quarterDisk * (1.0 - 1.0 / std::numbers::sqrt2), 1.0e-14, "sr");
    // The projected cap is a 60-degree sector minus two projected 45-degree sectors.
    requireSimulationNear(failures, "Two edge crossings with the cell center in darkness", projected({-1, -1, 1}),
                          std::numbers::pi / 6.0 - quarterDisk / std::numbers::sqrt3, 1.0e-14, "sr");
    return failures;
}

} // namespace derivean::simulation::test
