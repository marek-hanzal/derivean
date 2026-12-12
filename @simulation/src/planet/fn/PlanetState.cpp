#include "planet/fn/PlanetState.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "insolation/fn/IncidentSunlight.hpp"
#include "planet/fn/InitializePlanetMaterials.hpp"
#include "planet/fn/SolvePlanetInterior.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <utility>

namespace derivean::simulation::planet {

namespace {

std::optional<PlanetState> evaluatePlanet(PlanetConfiguration configuration,
                                          std::shared_ptr<const sphere::VoronoiSphereGrid> grid,
                                          std::shared_ptr<const PlanetMaterials> materials,
                                          time::SimulationClock target, const PlanetState* confirmed) {
    auto orbit = astronomy::makeInitialOrbitConfiguration();
    orbit.modernSolarCoronaDensityModel = astronomy::SolarCoronaDensityModel::PredictiveScienceEclipse2020;
    PlanetState candidate{};
    candidate.configuration = configuration;
    candidate.grid = std::move(grid);
    candidate.materials = std::move(materials);
    if (!candidate.materials || candidate.materials->magmaOcean.cells.size() != candidate.grid->totalCellCount) {
        return std::nullopt;
    }
    candidate.clock = target;
    candidate.astronomy = astronomy::evaluatePlanetSkyAstronomy(orbit, target);
    const auto& planet = candidate.astronomy.planet;
    if (!std::isfinite(planet.wrappedSpinPhaseRadians) || !std::isfinite(planet.earthMoonDistanceMeters) ||
        !insolation::evaluateIncidentIrradiance(*candidate.grid, planet,
                                                candidate.incidentSolarIrradianceWattsPerSquareMeter)) {
        return std::nullopt;
    }
    if (confirmed && !insolation::integrateIncidentSunlight(*candidate.grid, orbit, confirmed->clock, target,
                                                            confirmed->astronomy.planet.solarDaySeconds,
                                                            candidate.incidentSolarEnergy)) {
        return std::nullopt;
    }
    return candidate;
}

} // namespace

std::optional<PlanetState> initializePlanet(PlanetConfiguration configuration) {
    const auto level = configuration.subdivisionLevel;
    if (level != sphere::standardPlanetarySubdivisionLevel && level != sphere::highDetailPlanetarySubdivisionLevel) {
        return std::nullopt;
    }
    const auto history = formation::buildPreImpactState(configuration.seed,
                                                        astronomy::makeInitialOrbitConfiguration().earthMassKilograms);
    if (!history) {
        return {};
    }
    auto solution = solvePlanetInterior(*history);
    if (!solution) {
        return std::nullopt;
    }
    auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(level, solution->radiusMeters);
    if (!grid || grid->totalCellCount != sphere::computeIcosahedralCellCount(level)) {
        return std::nullopt;
    }
    auto materials = initializePlanetMaterials(*grid, std::move(*solution));
    return evaluatePlanet(configuration, std::move(grid), std::move(materials), {}, nullptr);
}

std::optional<PlanetState> advancePlanet(const PlanetState& confirmed, time::SimulationClock target) {
    if (!confirmed.grid || !time::isFiniteSimulationClock(confirmed.clock) || !time::isFiniteSimulationClock(target) ||
        time::compareSimulationClocks(target, confirmed.clock) <= 0) {
        return std::nullopt;
    }
    return evaluatePlanet(confirmed.configuration, confirmed.grid, confirmed.materials, target, &confirmed);
}

} // namespace derivean::simulation::planet
