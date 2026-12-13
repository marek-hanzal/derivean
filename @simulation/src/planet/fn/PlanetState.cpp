#include "planet/fn/PlanetState.hpp"
#include "planet/fn/EvaluatePlanet.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "insolation/fn/IncidentSunlight.hpp"
#include "planet-transfer/fn/ApplyMaterialTransfer.hpp"
#include "planet/fn/AssemblePlanet.hpp"
#include "planet/fn/SolvePlanetInterior.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-volume/fn/Volume.hpp"

#include "silicate-motion/fn/Evolve.hpp"
#include <cmath>
#include <utility>

namespace derivean::simulation::planet {

std::optional<PlanetState> evaluatePlanet(PlanetConfiguration configuration,
                                          std::shared_ptr<const world::WorldGrid> grid,
                                          std::shared_ptr<const PlanetMaterials> materials,
                                          time::SimulationClock target, const PlanetState* confirmed) {
    auto orbit = astronomy::makeInitialOrbitConfiguration();
    orbit.modernSolarCoronaDensityModel = astronomy::SolarCoronaDensityModel::PredictiveScienceEclipse2020;
    PlanetState candidate{};
    candidate.configuration = configuration;
    candidate.grid = std::move(grid);
    candidate.materials = std::move(materials);
    if (!candidate.materials || !candidate.materials->inventory ||
        candidate.materials->inventory->grid != candidate.grid ||
        candidate.materials->magmaOcean.cells.size() != candidate.grid->totalCellCount) {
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

std::optional<PlanetState> initializePlanet(PlanetConfiguration configuration) {
    auto solution =
        selectPlanetInterior(configuration.seed, astronomy::makeInitialOrbitConfiguration().earthMassKilograms);
    if (!solution) {
        return std::nullopt;
    }
    auto assembly = assemblePlanet(std::move(*solution));
    if (!assembly) {
        return std::nullopt;
    }
    return evaluatePlanet(configuration, std::move(assembly->grid), std::move(assembly->materials), {}, nullptr);
}

std::shared_ptr<const PlanetMaterials> coarsenCalculation(const PlanetMaterials& materials, VolumeCoarsening site) {
    if (!materials.inventory || !materials.inventory->grid) {
        return {};
    }
    const auto& grid = *materials.inventory->grid;
    if (site.cellIndex >= grid.totalCellCount) {
        return {};
    }
    const auto leaf = world::sampleVolume(grid, materials.inventory->partition, grid.cellDirections[site.cellIndex],
                                          site.depthMeters);
    if (!leaf) {
        return {};
    }
    auto inventory = std::make_shared<world::MaterialInventory>(*materials.inventory);
    if (!world::coarsenAtLeaf(grid, inventory->partition, leaf->address)) {
        return {};
    }
    auto result = std::make_shared<PlanetMaterials>(materials);
    if (result->flowOrigin) {
        auto origin = std::make_shared<world::MaterialInventory>(*result->flowOrigin->inventory);
        origin->partition = inventory->partition;
        result->flowOrigin->inventory = std::move(origin);
    }
    result->inventory = std::move(inventory);
    return result;
}

std::optional<PlanetState> advancePlanet(const PlanetState& confirmed, time::SimulationClock target,
                                         StepProgress* progress, const MaterialAction* action) {
    if (!confirmed.grid || !confirmed.materials || !time::isFiniteSimulationClock(confirmed.clock) ||
        !time::isFiniteSimulationClock(target) || time::compareSimulationClocks(target, confirmed.clock) <= 0 ||
        (progress && progress->cancelled.load(std::memory_order_relaxed))) {
        return std::nullopt;
    }
    auto materials = confirmed.materials;
    if (action) {
        const auto* transfer = std::get_if<MaterialTransfer>(action);
        materials = transfer ? applyMaterialTransfer(*materials, *transfer, confirmed.clock, progress)
                             : coarsenCalculation(*materials, std::get<VolumeCoarsening>(*action));
        if (!materials) {
            return {};
        }
    }
    materials = motion::evolve(*materials, confirmed.clock, target, progress);
    if (!materials) {
        return {};
    }
    auto candidate = evaluatePlanet(confirmed.configuration, confirmed.grid, std::move(materials), target, &confirmed);
    if (progress && candidate) {
        if (progress->cancelled.load(std::memory_order_relaxed)) {
            return std::nullopt;
        }
        progress->fraction.store(1.0, std::memory_order_relaxed);
    }
    return candidate;
}

} // namespace derivean::simulation::planet
