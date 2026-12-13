#include "fault-history/fn/FaultHistory.hpp"

#include "fault-response/fn/FaultTrial.hpp"
#include "fault-survey/fn/IndexFaults.hpp"
#include "magma-outlet/fn/SurfaceHost.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::planet {

std::shared_ptr<const FaultSurvey> surveyFaults(const world::WorldGrid& grid, const SilicateColumnState& columns,
                                                const FaultState& state, std::span<const world::MagmaOutlet> outlets) {
    const auto width = grid.totalCellCount;
    const auto hosts = surfaceHostStocks(columns, outlets);
    if (!hosts || state.markers.size() != width || columns.heightMeters.size() != width) {
        return {};
    }
    auto survey = std::make_shared<FaultSurvey>();
    for (std::uint32_t index = 0; index < width; ++index) {
        const auto& marker = state.markers[index];
        const auto& response = marker.response;
        if (!response.fractured) {
            continue;
        }
        const auto cell = world::locateSurfaceCell(grid, marker.direction);
        if (cell >= width) {
            return {};
        }
        const auto thermal = silicateThermalState(hostSpecificEnergy(columns, *hosts, cell), 0.);
        if (!thermal) {
            return {};
        }
        const auto strength = silicateStrength(*thermal, 0., 0.);
        if (!strength) {
            return {};
        }
        const auto origin = world::scaleVector(marker.direction, grid.planetRadiusMeters + columns.heightMeters[cell]);
        const auto strike = world::computeCrossProduct(marker.direction, marker.normal);
        const world::MaterialFrame frame{origin, {marker.normal, strike, marker.direction}};
        survey->traces.push_back({index, cell, marker.firstFailure, frame, marker.lengthMeters, marker.depthMeters,
                                  response.openingMeters, response.strikeSlipMeters, response.verticalSlipMeters,
                                  marker.accumulatedSlipMeters,
                                  fault::normalModulusPascals(*strength) * response.elasticNormalStrain,
                                  strength->shearModulusPascals * response.elasticStrikeStrain,
                                  strength->shearModulusPascals * response.elasticVerticalStrain, marker.tensileFailure,
                                  marker.shearFailure});
    }
    if (!indexFaults(grid, *survey)) {
        return {};
    }
    return survey;
}

} // namespace derivean::simulation::planet
