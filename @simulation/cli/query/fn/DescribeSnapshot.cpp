#include "query/fn/DescribeSnapshot.hpp"

#include "planet-probe/fn/DescribeAtmosphere.hpp"
#include "planet-probe/fn/DescribeChemistry.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace derivean::simulation::query {
namespace {

nlohmann::json describeBalances(const planet::PlanetMaterials& materials) {
    const auto& history = materials.preImpact;
    const auto& silicate = materials.magmaOcean;
    const auto& core = materials.liquidCore.elements;
    const auto& gas = materials.atmosphere.elements;
    const double metalMass = std::accumulate(core.begin(), core.end(), 0.0);
    const double gasMass = std::accumulate(gas.begin(), gas.end(), 0.0);
    const double totalMass = metalMass + gasMass + silicate.silicateMassKilograms;
    const double originalMass = history.target.massKilograms + history.impactor.massKilograms;
    const double massBeforeContact =
        silicate.silicateMassKilograms + atmosphere::massFromRockKilograms(materials.atmosphere);
    const double heatBeforeContact = silicate.internalEnergyJoules - silicate.assemblyReferenceChangeJoules -
                                     silicate.mechanicalChangeJoules +
                                     atmosphere::energyFromRockJoules(materials.atmosphere);
    const double inherited = massBeforeContact * materials.impactBudget.inheritedEnthalpyJoulesPerKilogram;
    auto elements = nlohmann::json::object();
    for (std::size_t index = 0; index < silicate.elements.size(); ++index) {
        elements[chemistry::elementNames[index]] = silicate.elements[index];
    }
    return {
        {"silicateElementMassesKilograms", std::move(elements)},
        {"initialStateOnly", !silicate.evolved && materials.inventory->history.empty()},
        {"massKilograms", totalMass},
        {"massResidualKilograms", totalMass - originalMass},
        {"metalMassKilograms", metalMass},
        {"gasMassKilograms", gasMass},
        {"silicateMassKilograms", silicate.silicateMassKilograms},
        {"silicateInternalEnergyJoules", silicate.internalEnergyJoules},
        {"silicatePotentialEnthalpyJoules", silicate.potentialEnthalpyJoules},
        {"assemblyReferenceChangeJoules", silicate.assemblyReferenceChangeJoules},
        {"mechanicalChangeJoules", silicate.mechanicalChangeJoules},
        {"gasBoundaryWorkJoules", silicate.gasBoundaryWorkJoules},
        {"heatingResidualJoules", (heatBeforeContact - inherited) - materials.impactBudget.mantleHeatingJoules},
    };
}

} // namespace

nlohmann::json describeSnapshot(const planet::PlanetState& state, const PlanetQuery& query, std::uint64_t revision) {
    const auto& grid = *state.grid;
    const auto direction = query.direction.value_or(grid.cellDirections.at(query.surfaceCellIndex));
    const auto cell = query.direction ? world::locateSurfaceCell(grid, direction) : query.surfaceCellIndex;
    auto volume = planet::describeVolume(*state.materials, direction, query.depthMeters, query.horizontalRefinements,
                                         query.depthRefinements, query.voxel, query.historyPortionIdentifier);
    if (volume.is_null() || cell >= grid.totalCellCount) {
        throw std::invalid_argument("Cannot resolve depth, refinement or voxel geometry on this grid");
    }
    const auto& interval = state.incidentSolarEnergy;
    return {
        {"seed", std::to_string(state.configuration.seed)},
        {"snapshotRevision", revision},
        {"observedClock", {{"epochSeconds", state.clock.epochSeconds}, {"localSeconds", state.clock.localSeconds}}},
        {"totalCellCount", grid.totalCellCount},
        {"panelWidth", grid.panelWidth},
        {"collisionCandidate", state.materials->preImpact.collisionCandidate},
        {"planetRadiusMeters", grid.planetRadiusMeters},
        {"outerRadiusMeters", grid.outerRadiusMeters},
        {"cellIndex", cell},
        {"areaSquareMeters", grid.cellAreasSquareMeters.at(cell)},
        {"incidentSolarIrradianceWattsPerSquareMeter", state.incidentSolarIrradianceWattsPerSquareMeter.at(cell)},
        {"incidentSolarEnergyJoulesPerSquareMeter",
         interval ? nlohmann::json(interval->joulesPerSquareMeter.at(cell)) : nullptr},
        {"solarEnergyIntervalSeconds", interval ? nlohmann::json(interval->durationSeconds) : nullptr},
        {"balances", describeBalances(*state.materials)},
        {"atmosphere", planet::describeAtmosphere(state.materials->atmosphere)},
        {"atmosphereColumn", planet::describeAtmosphereColumn(state.materials->atmosphere.columns.at(cell),
                                                              grid.cellAreasSquareMeters.at(cell))},
        {"chemistry", planet::describeChemistry(*state.materials)},
        {"materialTransfers", planet::describeLatestTransfers(*state.materials->inventory)},
        {"volume", std::move(volume)},
    };
}

} // namespace derivean::simulation::query
