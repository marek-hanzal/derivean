#include "free-surface/fn/FreeSurface.hpp"

#include "free-surface/fn/SurfaceInputs.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

void recordRequest(SurfaceExchange& column, double neighborHeadMeters, double outwardKilograms) {
    const double drop = column.excessHeadMeters - neighborHeadMeters;
    column.maximumFallMeters = std::max(column.maximumFallMeters, 0.5 * drop);
    column.maximumRiseMeters = std::max(column.maximumRiseMeters, -0.5 * drop);
    column.outgoingKilograms += std::max(0., outwardKilograms);
    column.incomingKilograms += std::max(0., -outwardKilograms);
}

// Limit each direction separately. A membrane correction can use the
// gross demand already allowed by the two pressure modes, or half of the
// largest neighbouring head difference in actual sector volume.
bool limitRequests(SurfaceExchange& column, double heightMeters, double radius, double area, double density) {
    const double current = radius + heightMeters;
    const double angle = area / (radius * radius);
    const auto capacity = [&](double change) {
        return density * world::integratedVolumeCubicMeters(angle, current, current + change, change);
    };
    const double incoming = std::max(capacity(column.maximumRiseMeters), column.pressureInflowKilograms);
    const double outgoing =
        std::max(-capacity(-std::min(column.maximumFallMeters, current)), column.pressureOutflowKilograms);
    if (!std::isfinite(incoming) || !std::isfinite(outgoing) || !std::isfinite(column.incomingKilograms) ||
        !std::isfinite(column.outgoingKilograms)) {
        return false;
    }
    if (column.incomingKilograms > incoming) {
        column.incomingFraction = incoming / column.incomingKilograms;
    }
    if (column.outgoingKilograms > outgoing) {
        column.outgoingFraction = outgoing / column.outgoingKilograms;
    }
    return true;
}

} // namespace

bool limitSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                          std::span<const double> heightMeters, double densityKilogramsPerCubicMeter,
                          std::span<SurfaceExchange> columns, std::span<double> signedMassKilograms,
                          std::span<double> basalMassKilograms) {
    if (basalMassKilograms.size() != edges.size() ||
        !validSurfaceInputs(grid, edges, heightMeters, densityKilogramsPerCubicMeter, columns, signedMassKilograms)) {
        return false;
    }
    const auto count = grid.totalCellCount;
    const auto radius = grid.planetRadiusMeters;
    // A correction may reverse any edge. Rebuild the bounds and requests
    // while keeping the opening head and its support readings across retries.
    for (std::size_t cell = 0; cell < count; ++cell) {
        auto& column = columns[cell];
        if (!std::isfinite(column.excessHeadMeters) || !validSurfaceColumn(grid, cell, heightMeters[cell])) {
            return false;
        }
        column = {.excessHeadMeters = column.excessHeadMeters,
                  .dynamicSupportMeters = column.dynamicSupportMeters,
                  .upperSupportMeters = column.upperSupportMeters,
                  .basalLoadPascals = column.basalLoadPascals,
                  .pressureInflowKilograms = column.pressureInflowKilograms,
                  .pressureOutflowKilograms = column.pressureOutflowKilograms};
    }
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto& edge = edges[index];
        const double request = signedMassKilograms[index];
        if (!validSurfaceEdge(grid, edges, index) || !std::isfinite(request) ||
            !std::isfinite(basalMassKilograms[index])) {
            return false;
        }
        auto& first = columns[edge.first];
        auto& second = columns[edge.second];
        recordRequest(first, second.excessHeadMeters, request);
        recordRequest(second, first.excessHeadMeters, -request);
    }
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        if (!limitRequests(columns[cell], heightMeters[cell], radius, grid.cellAreasSquareMeters[cell],
                           densityKilogramsPerCubicMeter)) {
            return false;
        }
    }
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto& first = columns[edges[index].first];
        const auto& second = columns[edges[index].second];
        auto& request = signedMassKilograms[index];
        // A wall has a single response to the two loads. Clipping only
        // the upper stock could leave a spurious basal mode in melt.
        if (request != 0.) {
            const double fraction = request > 0. ? std::min(first.outgoingFraction, second.incomingFraction)
                                                 : std::min(second.outgoingFraction, first.incomingFraction);
            request *= fraction;
            basalMassKilograms[index] *= fraction;
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
