#include "planet/fn/PlanetState.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "insolation/fn/IncidentSunlight.hpp"
#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "thermal-evolution/fn/EvolveHeat.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::simulation::planet {
astronomy::PlanetaryOrbitConfiguration planetOrbit() {
    auto orbit = astronomy::makeInitialOrbitConfiguration();
    orbit.modernSolarCoronaDensityModel = astronomy::SolarCoronaDensityModel::PredictiveScienceEclipse2020;
    return orbit;
}

bool hasReferenceGrid(const PlanetState& state) {
    return state.grid && state.materials && state.materials->inventory &&
           state.materials->inventory->grid == state.grid && state.grid->panelWidth == world::planetPanelWidth &&
           state.grid->totalCellCount == world::planetSurfaceCellCount &&
           state.grid->planetRadiusMeters == planetReferenceRadiusMeters &&
           state.grid->outerRadiusMeters == referenceRadiiMeters.back() &&
           std::ranges::equal(state.grid->sphericalRadiiMeters, referenceRadiiMeters);
}

bool evaluatePlanet(PlanetState& candidate) {
    if (!hasReferenceGrid(candidate) || !candidate.materials->hydrostaticProfile ||
        !time::isFiniteSimulationClock(candidate.clock) || time::compareSimulationClocks(candidate.clock, {}) < 0) {
        return false;
    }
    candidate.astronomy = astronomy::evaluatePlanetSkyAstronomy(planetOrbit(), candidate.clock);
    const auto& planet = candidate.astronomy.planet;
    return std::isfinite(planet.wrappedSpinPhaseRadians) && std::isfinite(planet.earthMoonDistanceMeters) &&
           insolation::evaluateIncidentIrradiance(*candidate.grid, planet,
                                                  candidate.incidentSolarIrradianceWattsPerSquareMeter);
}

std::optional<PlanetState> initializePlanet(PlanetConfiguration configuration) {
    PlanetState initial{};
    initial.configuration = configuration;
    initial.grid = world::buildWorldGrid(world::planetPanelWidth, referenceRadiiMeters, planetReferenceRadiusMeters);
    auto inventory = makeInitialInventory(initial.grid, configuration.seed);
    if (!inventory) {
        return std::nullopt;
    }
    auto profile = deriveHydrostaticProfile(*inventory);
    initial.materials = buildPlanetMaterials(std::move(*inventory), std::move(profile));
    if (!evaluatePlanet(initial)) {
        return std::nullopt;
    }
    return initial;
}

namespace {
// Both paths enter with the real preceding state. Only the anchor-based
// solve may have run independently. Keep all other evolution here.
std::optional<PlanetState> advance(const PlanetState& confirmed, time::SimulationClock target, StepProgress* progress,
                                   std::optional<PlanetState> prepared) {
    if (!time::isFiniteSimulationClock(confirmed.clock) || time::compareSimulationClocks(confirmed.clock, {}) < 0 ||
        !time::isFiniteSimulationClock(target) || time::compareSimulationClocks(target, confirmed.clock) <= 0 ||
        (progress && progress->cancelled.load(std::memory_order_relaxed))) {
        return std::nullopt;
    }
    const bool heatPrepared = prepared.has_value();
    auto candidate = heatPrepared ? std::move(*prepared) : PlanetState{};
    candidate.configuration = confirmed.configuration;
    candidate.grid = confirmed.grid;
    if (!heatPrepared) {
        candidate.materials = confirmed.materials;
    }
    candidate.clock = target;
    if (!evaluatePlanet(candidate) ||
        !insolation::integrateIncidentSunlight(*candidate.grid, planetOrbit(), confirmed.clock, target,
                                               confirmed.astronomy.planet.solarDaySeconds,
                                               candidate.incidentSolarEnergy, progress) ||
        (!heatPrepared && !evolveHeat(confirmed, candidate, planetOrbit(), progress))) {
        return std::nullopt;
    }
    if (progress) {
        if (progress->cancelled.load(std::memory_order_relaxed)) {
            return std::nullopt;
        }
        progress->fraction.store(1.0, std::memory_order_relaxed);
    }
    return candidate;
}

} // namespace

std::optional<PlanetState> advancePlanet(const PlanetState& confirmed, time::SimulationClock target,
                                         StepProgress* progress) {
    return advance(confirmed, target, progress, {});
}

bool sharesPlanetInterval(const PlanetState& source, time::SimulationClock target) {
    return validThermalInterval(source.thermal.anchor, source.clock) && time::isFiniteSimulationClock(target) &&
           time::compareSimulationClocks(source.clock, target) < 0 &&
           time::compareSimulationClocks(target, nextThermalAnchor(source.thermal.anchor)) <= 0;
}

std::optional<PlanetState> advancePlanetPulse(const PlanetState& source, time::SimulationClock target,
                                              const std::function<const PlanetState*()>& predecessor) {
    if (!predecessor || !sharesPlanetInterval(source, target) || !hasReferenceGrid(source) ||
        !source.materials->hydrostaticProfile) {
        return std::nullopt;
    }
    PlanetState candidate{};
    candidate.clock = target;
    candidate.grid = source.grid;
    candidate.configuration = source.configuration;
    candidate.materials = source.materials;
    if (!evolveHeat(source, candidate, planetOrbit(), nullptr)) {
        return std::nullopt;
    }
    const auto* previous = predecessor();
    if (!previous || !previous->materials || previous->materials->network != source.materials->network ||
        previous->grid != source.grid || previous->configuration.seed != source.configuration.seed ||
        !time::areSimulationClocksEqual(previous->thermal.anchor, source.thermal.anchor) ||
        time::compareSimulationClocks(previous->clock, source.clock) <= 0) {
        return std::nullopt;
    }
    return advance(*previous, target, nullptr, std::move(candidate));
}

} // namespace derivean::simulation::planet
