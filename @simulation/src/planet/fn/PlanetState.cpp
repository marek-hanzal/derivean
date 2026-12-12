#include "planet/fn/PlanetState.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "convection/fn/MixMantle.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "insolation/fn/IncidentSunlight.hpp"
#include "magma/fn/ConservesMantleInventory.hpp"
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

std::optional<PlanetState> advancePlanet(const PlanetState& confirmed, time::SimulationClock target,
                                         StepProgress* progress) {
    if (!confirmed.grid || !time::isFiniteSimulationClock(confirmed.clock) || !time::isFiniteSimulationClock(target) ||
        time::compareSimulationClocks(target, confirmed.clock) <= 0) {
        return std::nullopt;
    }
    if (!confirmed.materials) {
        return {};
    }
    const auto& step = confirmed.materials->mantleStep;
    if (progress && progress->cancelled.load(std::memory_order_relaxed)) {
        return {};
    }
    if (step && (!time::isFiniteSimulationClock(step->clock) || !time::isFiniteSimulationClock(step->end) ||
                 time::compareSimulationClocks(step->clock, confirmed.clock) > 0 ||
                 time::compareSimulationClocks(step->end, confirmed.clock) <= 0)) {
        return {};
    }
    // Sharing is exact. The split clock still advances on every pulse, even
    // when the binary64 solver would see the identical interval and inputs.
    const bool sameSample = step && time::compareSimulationClocks(target, step->end) < 0 &&
                            convection::mantleSampleSeconds(target, step->clock) ==
                                convection::mantleSampleSeconds(confirmed.clock, step->clock);
    if (sameSample || (!step && confirmed.materials->magmaOcean.maximumNormalizedMixingRatePerSecond == 0.0)) {
        return evaluatePlanet(confirmed.configuration, confirmed.grid, confirmed.materials, target, &confirmed);
    }
    auto materials = std::make_shared<PlanetMaterials>(*confirmed.materials);
    auto& ocean = materials->magmaOcean;
    if (!convection::mixMantle(ocean, *confirmed.grid, confirmed.clock, target, materials->mantleStep, progress)) {
        return {};
    }
    const auto& history = materials->preImpact;
    chemistry::ElementMasses retained{};
    for (std::size_t element = 0; element < retained.size(); ++element) {
        retained[element] = history.target.silicateElements[element] + history.impactor.silicateElements[element] -
                            materials->atmosphere.elements[element];
    }
    if (!magma::conservesMantleInventory(ocean, retained, materials->impactBudget)) {
        return {};
    }
    return evaluatePlanet(confirmed.configuration, confirmed.grid, std::move(materials), target, &confirmed);
}

} // namespace derivean::simulation::planet
