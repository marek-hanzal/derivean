#include "SimulationTestSupport.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "insolation-mean/fn/MeanSunlight.hpp"
#include "insolation/fn/IncidentSunlight.hpp"
#include "insolation/fn/ProjectedSunlitSolidAngle.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::test {
namespace {

using insolation::meanSunlightWattsPerSquareMeter;
constexpr auto modern = chronology::planetGenerationEnd;
constexpr std::uint32_t width = 5;
const auto equator = world::surfaceIndex(width, 0, 2, 2);
const auto north = world::surfaceIndex(width, 2, 2, 2);
const auto south = world::surfaceIndex(width, 3, 2, 2);
const std::array samples{equator, world::surfaceIndex(width, 5, 0, 1), world::surfaceIndex(width, 3, 2, 3), north};

double interceptedWatts(const world::WorldGrid& grid, const std::vector<double>& flux) {
    return std::inner_product(flux.begin(), flux.end(), grid.cellAreasSquareMeters.begin(), 0.0);
}

void checkSolarDay(int& failures, const world::WorldGrid& grid) {
    auto orbit = astronomy::makeInitialOrbitConfiguration();
    orbit.enableTidalSpinEvolution = false;
    orbit.fixedSolarOrbit = astronomy::SolarOrbitElements{};
    const auto period = astronomy::evaluatePlanetaryAstronomy(orbit, modern).solarDaySeconds;
    std::optional<insolation::IncidentSolarEnergy> energy;
    const auto annual = meanSunlightWattsPerSquareMeter(grid, orbit, modern);
    if (!annual || annual->size() != grid.totalCellCount ||
        !insolation::integrateIncidentSunlight(grid, orbit, modern, time::advanceSimulationClock(modern, period),
                                               period, energy) ||
        !energy || energy->joulesPerSquareMeter.size() != grid.totalCellCount) {
        requireSimulationCondition(failures, false, "Circular untilted control provides both a day and an annual mean");
        return;
    }
    // With no seasons or distance changes every day is equivalent. The drift of
    // stellar irradiance during the day is below 1e-9 W/m². Surface quadrature
    // resolves even the cusp at the pole to within 0.002 W/m².
    double maximumError = 0.0;
    for (std::size_t cell = 0; cell < grid.totalCellCount; ++cell) {
        maximumError = std::max(maximumError, std::abs((*annual)[cell] - energy->joulesPerSquareMeter[cell] / period));
    }
    requireSimulationNear(failures, "Full solar day at zero tilt and eccentricity, maximum cell error", maximumError,
                          0.0, 0.002, "W/m²");
    requireSimulationCondition(failures, (*annual)[north] > 0.0 && (*annual)[north] < (*annual)[equator],
                               "A cell centered on the unlit pole still intercepts sunlight off center");
}

// Independent midpoint rule in elapsed time and hour angle. Use moving Kepler
// distance and declination, then clip each actual polygon at each terminator.
// The prescribed orbit holds its elements fixed during the reference year.
std::array<double, samples.size()> timeMean(const world::WorldGrid& grid,
                                            const astronomy::PlanetaryOrbitConfiguration& orbit, int divisions) {
    std::array<double, samples.size()> sums{};
    for (int season = 0; season < divisions; ++season) {
        const double seconds = orbit.orbitalPeriodSeconds * ((season + 0.5) / divisions);
        const auto sky = astronomy::evaluatePlanetaryAstronomy(orbit, time::advanceSimulationClock(modern, seconds));
        const double beam = astronomy::solarIrradianceAtDistance(sky.referenceSolarIrradianceWattsPerSquareMeter,
                                                                 sky.sunDistanceMeters);
        const double horizontal = std::cos(sky.solarDeclinationRadians);
        const double vertical = std::sin(sky.solarDeclinationRadians);
        for (int spin = 0; spin < divisions; ++spin) {
            const double angle = 2.0 * std::numbers::pi * ((spin + 0.5) / divisions);
            const world::Vector3Double direction{horizontal * std::cos(angle), vertical, horizontal * std::sin(angle)};
            for (std::size_t index = 0; index < samples.size(); ++index) {
                sums[index] += beam * insolation::projectedSunlitSolidAngle(
                                          grid.cellPolygonCornerDirections[samples[index]], direction);
            }
        }
    }
    for (std::size_t index = 0; index < samples.size(); ++index) {
        sums[index] *= grid.planetRadiusMeters * grid.planetRadiusMeters /
                       (grid.cellAreasSquareMeters[samples[index]] * divisions * divisions);
    }
    return sums;
}

void checkTimeMean(int& failures, const world::WorldGrid& grid) {
    auto orbit = astronomy::makeInitialOrbitConfiguration();
    orbit.fixedSolarOrbit = astronomy::SolarOrbitElements{0.06, 0.41, 1.1};
    const auto flux = meanSunlightWattsPerSquareMeter(grid, orbit, modern).value();
    // 0.002 W/m² allows for both quadratures. The largest observed refinement
    // change here is under 0.0004 W/m², including the cell straddling the polar circle.
    const auto coarse = timeMean(grid, orbit, 128);
    const auto fine = timeMean(grid, orbit, 256);
    for (std::size_t index = 0; index < samples.size(); ++index) {
        char description[128];
        std::snprintf(description, sizeof(description), "e=0.06, tilt=0.41 rad, cell %u, 128² vs 256² samples",
                      samples[index]);
        requireSimulationNear(failures, description, coarse[index], fine[index], 0.002, "W/m²");
        std::snprintf(description, sizeof(description), "e=0.06, tilt=0.41 rad, cell %u, annual vs time integral",
                      samples[index]);
        requireSimulationNear(failures, description, flux[samples[index]], fine[index], 0.002, "W/m²");
    }
    orbit.fixedSolarOrbit->perihelionLongitudeRadians += 0.8;
    orbit.initialSpinPhaseRadians += 0.9;
    orbit.initialMeanSolarLongitudeRadians -= 1.3;
    requireSimulationCondition(failures, meanSunlightWattsPerSquareMeter(grid, orbit, modern) == flux,
                               "Changing apsides, spin phase and orbital phase leaves the annual mean unchanged");
}

void checkPower(int& failures, const world::WorldGrid& grid) {
    const auto orbit = astronomy::makeInitialOrbitConfiguration();
    const auto early = meanSunlightWattsPerSquareMeter(grid, orbit, {}).value();
    const auto late = meanSunlightWattsPerSquareMeter(grid, orbit, modern).value();
    const auto middle = meanSunlightWattsPerSquareMeter(grid, orbit, {modern.epochSeconds / 2.0}).value();
    insolation::SpinProjection spin;
    requireSimulationCondition(failures,
                               meanSunlightWattsPerSquareMeter(grid, orbit, {}, &spin) == early &&
                                   meanSunlightWattsPerSquareMeter(grid, orbit, {modern.epochSeconds / 2.0}, &spin) ==
                                       middle &&
                                   meanSunlightWattsPerSquareMeter(grid, orbit, modern, &spin) == late,
                               "Reuse only the angular integral until the tilt changes");
    // Gough's denominator falls from 1.4 to 1.2 while the early elements are held fixed.
    requireSimulationNear(failures, "Half-age stellar brightening at unchanged tilt and eccentricity",
                          middle[north] / early[north], 1.4 / 1.2, 1.0e-12, "ratio");
    const double disk = std::numbers::pi * grid.planetRadiusMeters * grid.planetRadiusMeters;
    // Uninterpolated IMCCE La2004 rows -40000 and 0 kyr. Allow for summing
    // polygon powers in binary64, separately from the local quadrature error.
    constexpr double earlyEccentricity = 0.02682647819556797;
    constexpr double lateEccentricity = 0.01670236225492288;
    const double initialWatts = disk * 1361.0 / (1.4 * std::sqrt(1.0 - earlyEccentricity * earlyEccentricity));
    const double presentWatts = disk * 1361.0 / std::sqrt(1.0 - lateEccentricity * lateEccentricity);
    requireSimulationNear(failures, "Intercepted disk at 0 years", interceptedWatts(grid, early), initialWatts,
                          initialWatts * 1.0e-12, "W");
    requireSimulationNear(failures, "Intercepted disk at 4.568 Gyr", interceptedWatts(grid, late), presentWatts,
                          presentWatts * 1.0e-12, "W");
    requireSimulationCondition(failures,
                               meanSunlightWattsPerSquareMeter(grid, orbit, {modern.epochSeconds - 32.0, 32.0}) == late,
                               "An equivalent split of the generation clock preserves the annual field");
}

void checkSensitivity(int& failures, const world::WorldGrid& grid) {
    auto orbit = astronomy::makeInitialOrbitConfiguration();
    orbit.fixedSolarOrbit = astronomy::SolarOrbitElements{};
    const auto flat = meanSunlightWattsPerSquareMeter(grid, orbit, modern).value();
    orbit.fixedSolarOrbit->axialObliquityRadians = 0.41;
    const auto tilted = meanSunlightWattsPerSquareMeter(grid, orbit, modern).value();
    orbit.fixedSolarOrbit->axialObliquityRadians = std::numbers::pi / 2.0;
    const auto sideways = meanSunlightWattsPerSquareMeter(grid, orbit, modern).value();
    requireSimulationCondition(failures,
                               tilted[north] == tilted[south] && tilted[north] > flat[north] &&
                                   tilted[equator] < flat[equator] && sideways[north] > sideways[equator],
                               "Increasing tilt lights both poles equally and reverses the contrast at 90 degrees");
    orbit.fixedSolarOrbit->eccentricity = 0.06;
    const auto eccentric = meanSunlightWattsPerSquareMeter(grid, orbit, modern).value();
    requireSimulationNear(failures, "Change only eccentricity at the pole", eccentric[north] / sideways[north],
                          1.0 / std::sqrt(1.0 - 0.06 * 0.06), 1.0e-12, "ratio");
    orbit.enableSolarInsolation = false;
    const auto disabled = meanSunlightWattsPerSquareMeter(grid, orbit, modern).value();
    requireSimulationCondition(failures,
                               std::ranges::all_of(disabled,
                                                   [](double value) {
                                                       return value == 0.0;
                                                   }),
                               "Disabling sunlight produces a measured zero in every cell");
}

} // namespace

int runMeanSunlightTests() {
    int failures = 0;
    const auto grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    if (!grid) {
        requireSimulationCondition(failures, false, "Build five-wide panels with a cell centered on each pole");
        return failures;
    }
    checkSolarDay(failures, *grid);
    checkTimeMean(failures, *grid);
    checkPower(failures, *grid);
    checkSensitivity(failures, *grid);
    auto orbit = astronomy::makeInitialOrbitConfiguration();
    auto inconsistent = *grid;
    inconsistent.cellAreasSquareMeters.front() *= 2.0;
    requireSimulationCondition(failures, !meanSunlightWattsPerSquareMeter(inconsistent, orbit, modern),
                               "Refuse to normalize away a disk-area discrepancy");
    requireSimulationCondition(
        failures,
        !meanSunlightWattsPerSquareMeter({}, orbit, modern) && !meanSunlightWattsPerSquareMeter(*grid, orbit, {-1.0}) &&
            !meanSunlightWattsPerSquareMeter(*grid, orbit, {std::numeric_limits<double>::infinity()}),
        "Reject a missing grid or invalid clock");
    orbit.fixedSolarOrbit = astronomy::SolarOrbitElements{.eccentricity = 1.0};
    requireSimulationCondition(failures, !meanSunlightWattsPerSquareMeter(*grid, orbit, modern),
                               "A parabolic trajectory has no orbital mean");
    orbit.fixedSolarOrbit =
        astronomy::SolarOrbitElements{.axialObliquityRadians = std::numeric_limits<double>::quiet_NaN()};
    requireSimulationCondition(failures, !meanSunlightWattsPerSquareMeter(*grid, orbit, modern),
                               "Reject nonfinite axial tilt");
    orbit.fixedSolarOrbit.reset();
    orbit.solarMainSequenceAgeSeconds = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !meanSunlightWattsPerSquareMeter(*grid, orbit, modern),
                               "Reject nonfinite stellar age");
    orbit = astronomy::makeInitialOrbitConfiguration();
    orbit.presentSolarConstantWattsPerSquareMeter = -1.0;
    requireSimulationCondition(failures, !meanSunlightWattsPerSquareMeter(*grid, orbit, modern),
                               "Reject negative incident irradiance");
    return failures;
}

} // namespace derivean::simulation::test
