#include "query/fn/DescribeSnapshot.hpp"

#include "planet-probe/fn/DescribeFrame.hpp"
#include "planet-probe/fn/DescribeThermalBudget.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <stdexcept>
#include <string>
#include <utility>

namespace derivean::simulation::query {

nlohmann::json describeSnapshot(const planet::PlanetState& state, const PlanetQuery& query, std::uint64_t revision) {
    const auto& grid = *state.grid;
    const auto direction = query.direction.value_or(grid.cellDirections.at(query.surfaceCellIndex));
    const auto cell = query.direction ? world::locateSurfaceCell(grid, direction) : query.surfaceCellIndex;
    auto volume = planet::describeVolume(*state.materials, direction, query.depthMeters, query.horizontalRefinements,
                                         query.depthRefinements, query.voxel);
    if (volume.is_null() || cell >= grid.totalCellCount) {
        throw std::invalid_argument("Cannot resolve depth, refinement or voxel geometry on this grid");
    }
    const auto& interval = state.incidentSolarEnergy;
    return {
        {"seed", std::to_string(state.configuration.seed)},
        {"thermalBudget", planet::describeThermalBudget(state.thermal.budget)},
        {"snapshotRevision", revision},
        {"observedClock", {{"epochSeconds", state.clock.epochSeconds}, {"localSeconds", state.clock.localSeconds}}},
        {"totalCellCount", grid.totalCellCount},
        {"panelWidth", grid.panelWidth},
        {"planetRadiusMeters", grid.planetRadiusMeters},
        {"outerRadiusMeters", grid.outerRadiusMeters},
        {"cellIndex", cell},
        {"areaSquareMeters", grid.cellAreasSquareMeters.at(cell)},
        {"incidentSolarIrradianceWattsPerSquareMeter", state.incidentSolarIrradianceWattsPerSquareMeter.at(cell)},
        {"incidentSolarEnergyJoulesPerSquareMeter",
         interval ? nlohmann::json(interval->joulesPerSquareMeter.at(cell)) : nullptr},
        {"solarEnergyIntervalSeconds", interval ? nlohmann::json(interval->durationSeconds) : nullptr},
        {"sun",
         {{"directionUnit", planet::describeCoordinates(state.astronomy.planet.sunDirectionUnit)},
          {"meanSolarDaySeconds", state.astronomy.planet.solarDaySeconds}}},
        {"moon",
         {{"earthCenteredPositionMeters",
           planet::describeCoordinates(state.astronomy.moon.earthCenteredPositionMeters)}}},
        {"volume", std::move(volume)},
    };
}

} // namespace derivean::simulation::query
