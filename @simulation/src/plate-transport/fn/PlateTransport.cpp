#include "plate-transport/fn/PlateTransport.hpp"

#include "free-surface/fn/FreeSurface.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "plate-balance/fn/PlateBalance.hpp"
#include "plate-rheology/fn/PlateRheology.hpp"
#include "surface-strain/fn/SurfaceStrain.hpp"

namespace derivean::simulation::planet {
namespace {

bool openingSections(const world::WorldGrid& grid, const MantleNetwork& network, const SilicateColumnState& columns,
                     std::span<const double> openingEnergy, PlateWorkspace& plate, bool& connected) {
    const auto width = grid.totalCellCount;
    const auto melting = silicateMeltingInterval(0.);
    if (!melting || openingEnergy.size() != width || columns.massKilograms.size() != width * mantleLayers) {
        return false;
    }
    const double thickness = grid.planetRadiusMeters - grid.sphericalRadiiMeters[mantleLayers - 1];
    const double density = network.densityKilogramsPerCubicMeter;
    plate.sections.resize(width);
    for (std::size_t cell = 0; cell < width; ++cell) {
        const auto surface = silicateThermalState(openingEnergy[cell], *melting);
        if (!surface) {
            return false;
        }
        // The surface is the least connected part of this stock. Integrate
        // linear overburden with the midpoint rule, without a test duration.
        const double depth = thickness + columns.heightMeters[cell];
        const double pressure = 0.5 * density * network.gravityMetersPerSecondSquared * depth;
        const auto strength = silicateStrength(*surface, pressure, 0.);
        const double volume = columns.massKilograms[(mantleLayers - 1) * width + cell] / density;
        if (!strength || !(depth > 0. && volume > 0. && std::isfinite(volume))) {
            return false;
        }
        plate.sections[cell] = {*strength, depth, volume};
        connected = connected || strength->shearModulusPascals > 0.;
    }
    return true;
}

bool assembleResistance(const world::WorldGrid& grid, std::span<const FaultMarker> markers, PlateWorkspace& plate) {
    // Each material sample represents its opening square. Renormalise
    // overlapping samples within the current cell, including intact ones.
    plate.markerCells.resize(markers.size());
    for (std::size_t index = 0; index < markers.size(); ++index) {
        const auto& marker = markers[index];
        if (marker.lengthMeters > 0.) {
            const auto cell = world::locateSurfaceCell(grid, marker.direction);
            if (cell >= grid.totalCellCount) {
                return false;
            }
            plate.markerCells[index] = cell;
            plate.sections[cell].sampledAreaSquareMeters += marker.lengthMeters * marker.lengthMeters;
        }
    }
    for (std::size_t index = 0; index < markers.size(); ++index) {
        const auto& marker = markers[index];
        if (!marker.response.fractured) {
            continue;
        }
        if (!(marker.lengthMeters > 0. && marker.depthMeters > 0.)) {
            return false;
        }
        const auto cell = plate.markerCells[index];
        auto& section = plate.sections[cell];
        if (section.strength.shearModulusPascals == 0.) {
            continue;
        }
        const double weight = marker.lengthMeters * marker.lengthMeters / section.sampledAreaSquareMeters;
        // Rounded shares can sum to slightly more than one. Count each
        // volume at most once, even with multiple through cuts.
        const double fraction = std::min(1. - section.fracturedThicknessFraction,
                                         weight * std::min(1., marker.depthMeters / section.thicknessMeters));
        section.fracturedThicknessFraction += fraction;
        if (!addPlateContactResistance(plate.resistance[cell], marker, section.strength, plate.motion[cell],
                                       section.viscosityPascalSeconds, fraction * section.volumeCubicMeters)) {
            return false;
        }
    }
    // The part left intact is shared by all cuts, including when a cell has no samples.
    for (std::size_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const auto& section = plate.sections[cell];
        const double intactVolume = (1. - section.fracturedThicknessFraction) * section.volumeCubicMeters;
        addIntactPlateResistance(plate.resistance[cell], section.viscosityPascalSeconds * intactVolume);
    }
    return true;
}

bool balanceRequests(const world::WorldGrid& grid, const MantleNetwork& network,
                     std::span<const MantleResponse> responses, std::span<const double> upperResistance, double seconds,
                     MantleWorkspace& workspace) {
    const auto width = grid.totalCellCount;
    const auto edges = network.edges.size();
    const double density = network.densityKilogramsPerCubicMeter;
    auto& plate = workspace.plate;
    auto& surface = workspace.surfaceKilograms;
    auto loops = std::span{plate.coupledRates}.last(edges);
    plate.requestedKilogramsPerSecond.resize(edges);
    plate.correctionKilogramsPerSecond.resize(edges);
    plate.drag.resize(edges);
    for (std::size_t edge = 0; edge < edges; ++edge) {
        // A potential drop in J/kg drives two parallel mass rates. The
        // circulation resistance is Pa per m³/s, hence two density factors.
        const double loopMobility = density * density / upperResistance[edge];
        plate.drag[edge] = 1. / (plate.mobility[edge] + loopMobility);
        plate.requestedKilogramsPerSecond[edge] = loops[edge] * density + surface[edge] / seconds;
    }
    plate.motion.resize(width);
    if (!reconstructLayerMotion(*network.strain, plate.requestedKilogramsPerSecond, 1., grid.planetRadiusMeters,
                                plate.motion)) {
        return false;
    }
    const auto upper = responses.last(width);
    for (std::size_t cell = 0; cell < width; ++cell) {
        auto& section = plate.sections[cell];
        section.viscosityPascalSeconds =
            plateViscosity(upper[cell].dynamicViscosityPascalSeconds, section.strength, plate.motion[cell]);
    }
    if (!assembleResistance(grid, workspace.faults.state.markers, plate) ||
        !solvePlateBalance(*network.strain, plate.resistance, plate.drag, plate.requestedKilogramsPerSecond,
                           plate.correctionKilogramsPerSecond, plate.balance)) {
        return false;
    }
    for (std::size_t edge = 0; edge < edges; ++edge) {
        const double potential = plate.correctionKilogramsPerSecond[edge] * plate.drag[edge];
        loops[edge] += potential * density / upperResistance[edge];
        surface[edge] += potential * plate.mobility[edge] * seconds;
    }
    return true;
}

} // namespace

bool couplePlateTransport(const world::WorldGrid& grid, const MantleNetwork& network,
                          const SilicateColumnState& columns, std::span<const MantleResponse> responses,
                          std::span<const double> rates, std::span<const double> upperResistance, double seconds,
                          MantleWorkspace& workspace) {
    const auto edges = network.edges.size();
    const auto density = network.densityKilogramsPerCubicMeter;
    if (!network.strain || !(seconds > 0.) || workspace.faults.state.markers.size() != grid.totalCellCount ||
        rates.size() != (mantleLayers - 1) * edges || upperResistance.size() != edges ||
        !std::ranges::all_of(upperResistance, [](double value) {
            return value > 0. && std::isfinite(value);
        })) {
        return false;
    }
    auto& plate = workspace.plate;
    plate.exchange.resize(grid.totalCellCount);
    plate.mobility.resize(edges);
    workspace.surfaceKilograms.resize(edges);
    bool connected{};
    if (!requestSurfaceTransfer(grid, network.edges, responses, columns.heightMeters, density,
                                network.gravityMetersPerSecondSquared, seconds, workspace.surfaceKilograms,
                                plate.mobility, plate.exchange) ||
        !openingSections(grid, network, columns, workspace.faults.openingSpecificEnergy, plate, connected)) {
        return false;
    }
    plate.coupledRates.assign(rates.begin(), rates.end());
    plate.resistance.assign(grid.totalCellCount, PlateResistance{});
    if (connected && !balanceRequests(grid, network, responses, upperResistance, seconds, workspace)) {
        return false;
    }
    return limitSurfaceTransfer(grid, network.edges, columns.heightMeters, density, plate.exchange,
                                workspace.surfaceKilograms);
}

} // namespace derivean::simulation::planet
