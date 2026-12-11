#include "planet/fn/PlanetState.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>

namespace derivean::simulation::planet {

namespace {

std::optional<PlanetState> evaluateInstant(PlanetState candidate, time::SimulationClock target) {
    auto orbit = astronomy::makeInitialOrbitConfiguration();
    orbit.modernSolarCoronaDensityModel = astronomy::SolarCoronaDensityModel::PredictiveScienceEclipse2020;
    candidate.clock = target;
    candidate.astronomy = astronomy::evaluatePlanetSkyAstronomy(orbit, target);
    const auto& planet = candidate.astronomy.planet;
    if (!std::isfinite(planet.wrappedSpinPhaseRadians) ||
        !std::isfinite(planet.referenceSolarIrradianceWattsPerSquareMeter) ||
        !std::isfinite(planet.sunDistanceMeters) || planet.sunDistanceMeters <= 0.0 ||
        !std::isfinite(planet.earthMoonDistanceMeters) || !std::isfinite(planet.sunDirectionUnit.coordinateX) ||
        !std::isfinite(planet.sunDirectionUnit.coordinateY) || !std::isfinite(planet.sunDirectionUnit.coordinateZ)) {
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
    PlanetState initial{};
    initial.configuration = configuration;
    initial.grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(level, planetReferenceRadiusMeters);
    if (!initial.grid || initial.grid->totalCellCount != sphere::computeIcosahedralCellCount(level)) {
        return std::nullopt;
    }
    return evaluateInstant(initial, {});
}

std::optional<PlanetState> advancePlanet(const PlanetState& confirmed, time::SimulationClock target) {
    if (!confirmed.grid || !time::isFiniteSimulationClock(confirmed.clock) || !time::isFiniteSimulationClock(target) ||
        time::compareSimulationClocks(target, confirmed.clock) <= 0) {
        return std::nullopt;
    }
    return evaluateInstant(confirmed, target);
}

} // namespace derivean::simulation::planet
