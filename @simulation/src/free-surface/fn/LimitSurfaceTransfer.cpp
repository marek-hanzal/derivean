#include "free-surface/fn/FreeSurface.hpp"

#include "free-surface/fn/SurfaceInputs.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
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

// Only the wall response to an upper potential changes. Retain the rounding
// residuals of the ratio and the subtraction (|limited| <= |requested|) so
// cancellation near the one-mode limit preserves a small independent flux.
double correctedBasalMass(double basal, double requested, double limited, double mobility, double basalMobility) {
    const double ratio = basalMobility / mobility;
    const double ratioResidual = std::fma(-ratio, mobility, basalMobility) / mobility;
    const double change = limited - requested;
    const double changeResidual = limited - (change + requested);
    return std::fma(change, ratio, basal) + std::fma(change, ratioResidual, changeResidual * ratio);
}

} // namespace

bool limitSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                          std::span<const double> heightMeters, double densityKilogramsPerCubicMeter,
                          std::span<const PlateSection> sections, std::span<const double> mobility,
                          std::span<const double> basalMobility, std::span<SurfaceExchange> columns,
                          std::span<double> signedMassKilograms, std::span<double> basalMassKilograms) {
    const auto overlapsOutput = [&](std::span<const double> input) {
        return sharedSurfaceStorage(input, signedMassKilograms) || sharedSurfaceStorage(input, basalMassKilograms);
    };
    if (basalMassKilograms.size() != edges.size() || mobility.size() != edges.size() ||
        basalMobility.size() != edges.size() || (!sections.empty() && sections.size() != grid.totalCellCount) ||
        !validSurfaceInputs(grid, edges, heightMeters, densityKilogramsPerCubicMeter, columns, signedMassKilograms) ||
        sharedSurfaceStorage(heightMeters, basalMassKilograms) ||
        sharedSurfaceStorage(signedMassKilograms, basalMassKilograms) || overlapsOutput(mobility) ||
        overlapsOutput(basalMobility)) {
        return false;
    }
    const auto count = grid.totalCellCount;
    const auto radius = grid.planetRadiusMeters;
    // A correction may reverse any edge. Rebuild the bounds and requests
    // while keeping the opening head and its support readings across retries.
    for (std::size_t cell = 0; cell < count; ++cell) {
        auto& column = columns[cell];
        if (!sections.empty()) {
            const double shear = sections[cell].strength.shearModulusPascals;
            if (!(shear >= 0. && shear <= intactShearModulusPascals)) {
                return false;
            }
        }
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
            !std::isfinite(basalMassKilograms[index]) || !positiveFinite(mobility[index]) ||
            !std::isfinite(basalMobility[index])) {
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
        const auto& edge = edges[index];
        const auto& first = columns[edge.first];
        const auto& second = columns[edge.second];
        auto& request = signedMassKilograms[index];
        const double fraction = request > 0. ? std::min(first.outgoingFraction, second.incomingFraction)
                                             : std::min(second.outgoingFraction, first.incomingFraction);
        const double limited = request * fraction;
        if (limited == request) {
            continue;
        }
        // Exactly disconnected walls have no independent basal mode. Scale
        // that common mode directly so a blocked wall transfers exactly zero.
        const bool commonOnly = !sections.empty() && (sections[edge.first].strength.shearModulusPascals == 0. ||
                                                      sections[edge.second].strength.shearModulusPascals == 0.);
        auto& basal = basalMassKilograms[index];
        const double corrected =
            commonOnly ? basal * fraction
                       : correctedBasalMass(basal, request, limited, mobility[index], basalMobility[index]);
        if (!std::isfinite(corrected)) {
            return false;
        }
        request = limited;
        basal = corrected;
    }
    return true;
}

} // namespace derivean::simulation::planet
