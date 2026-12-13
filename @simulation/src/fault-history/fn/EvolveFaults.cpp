#include "fault-history/fn/FaultHistory.hpp"

#include "fault-history/fn/AdvectFault.hpp"
#include "fault-history/fn/SurfaceContact.hpp"
#include "fault-response/fn/FaultResponse.hpp"
#include "magma-outlet/fn/SurfaceHost.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

bool surfaceSamples(FaultWorkspace& workspace, const SilicateColumnState& columns, double seconds, bool& connected,
                    std::span<const world::MagmaOutlet> outlets) {
    const auto width = workspace.state.markers.size();
    const auto interval = silicateMeltingInterval(0.);
    const auto hosts = surfaceHostStocks(columns, outlets);
    if (!interval || !hosts || columns.heightMeters.size() != width ||
        workspace.openingSpecificEnergy.size() != width) {
        return false;
    }
    workspace.strength.resize(width);
    workspace.temperatureChangeKelvin.resize(width);
    workspace.temperatureKelvin.resize(width);
    for (std::size_t cell = 0; cell < width; ++cell) {
        const double energy = hostSpecificEnergy(columns, *hosts, cell);
        const auto initial = silicateThermalState(workspace.openingSpecificEnergy[cell], *interval);
        const auto final = silicateThermalState(energy, *interval);
        if (!initial || !final) {
            return false;
        }
        const auto strength = silicateStrength(*final, 0., seconds);
        if (!strength) {
            return false;
        }
        connected = connected || strength->shearModulusPascals > 0.;
        workspace.strength[cell] = *strength;
        workspace.temperatureKelvin[cell] = initial->temperatureKelvin;
        workspace.temperatureChangeKelvin[cell] = final->temperatureKelvin - initial->temperatureKelvin;
    }
    return true;
}

bool followContact(FaultMarker& marker, std::uint32_t index, const FaultWorkspace& workspace,
                   const world::WorldGrid& grid, const MantleNetwork& network, time::SimulationClock start,
                   double seconds) {
    const bool present = marker.lengthMeters > 0.;
    const auto cell = present ? world::locateSurfaceCell(grid, marker.direction) : index;
    if (cell >= grid.totalCellCount) {
        return false;
    }
    const auto& strength = workspace.strength[cell];
    if (strength.shearModulusPascals == 0.) {
        marker = {};
        return true;
    }
    const auto& motion = workspace.motion[cell];
    if (!present) {
        marker = initialContact(network.strain->stencils[cell], motion, workspace.temperatureKelvin, cell,
                                grid.cellAreasSquareMeters[cell]);
    }
    const auto loading = surfaceContactLoading(grid, workspace, marker, cell, seconds);
    if (!loading) {
        return false;
    }
    const auto result = advanceFaultResponse(marker.response, *loading);
    if (!result) {
        return false;
    }
    if (result->tensileFailure || result->shearFailure) {
        marker.tensileFailure = result->tensileFailure;
        marker.shearFailure = result->shearFailure;
        marker.firstFailure = time::advanceSimulationClock(start, seconds * result->failureFraction);
        // A representative shallow wall: the overburden at its toe equals
        // the failed bond strength. The law at the upper edge is unconfined.
        const double stress = result->tensileFailure ? strength.tensileStrengthPascals : strength.shearStrengthPascals;
        const double weight = network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared;
        marker.depthMeters = std::min(marker.lengthMeters, stress / weight);
    }
    const auto& response = result->response;
    marker.accumulatedSlipMeters += std::hypot(response.strikeSlipMeters - marker.response.strikeSlipMeters,
                                               response.verticalSlipMeters - marker.response.verticalSlipMeters);
    marker.response = response;
    advectFault(marker, motion.rotationRadians);
    return true;
}

} // namespace

bool evolveFaults(FaultWorkspace& workspace, const world::WorldGrid& grid, const MantleNetwork& network,
                  const SilicateColumnState& columns, std::span<const world::QuantityCount> transferred,
                  time::SimulationClock start, double seconds, MantleFlow* published,
                  std::span<const world::MagmaOutlet> outlets) {
    bool connected{};
    if (!network.strain || workspace.state.markers.size() != grid.totalCellCount ||
        !surfaceSamples(workspace, columns, seconds, connected, outlets)) {
        return false;
    }
    if (published) {
        published->openingFaults = std::make_shared<const FaultState>(workspace.state);
    }
    auto& markers = workspace.state.markers;
    if (connected) {
        workspace.motion.resize(grid.totalCellCount);
        if (!reconstructSurfaceStrain(*network.strain, transferred, workspace.openingHeightsMeters,
                                      columns.heightMeters, workspace.motion)) {
            return false;
        }
        for (std::uint32_t index = 0; index < grid.totalCellCount; ++index) {
            if (!followContact(markers[index], index, workspace, grid, network, start, seconds)) {
                return false;
            }
        }
    } else {
        std::ranges::fill(markers, FaultMarker{});
    }
    if (published) {
        published->faults = std::make_shared<const FaultState>(std::move(workspace.state));
    }
    return true;
}

} // namespace derivean::simulation::planet
