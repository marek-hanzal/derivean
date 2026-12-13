#pragma once

#include "free-surface/fn/FreeSurface.hpp"
#include "isostasy/fn/ReferenceIsostasy.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"

namespace derivean::simulation::planet {

// Split one half-space response by the fraction of the surface vertical
// velocity reaching the base (Eksinchol et al., Appendix A, equation 2).
// The same head in identical materials then gives the original volume
// flux, not two copies. Only upper transport resists the surface sheet.
[[nodiscard]] inline bool requestReliefTransfer(const world::WorldGrid& grid, const MantleNetwork& network,
                                                const SilicateColumnState& columns,
                                                std::span<const MantleResponse> responses, double seconds,
                                                MantleWorkspace& workspace) {
    const auto count = grid.totalCellCount;
    const auto edges = network.edges.size();
    auto& plate = workspace.plate;
    plate.exchange.resize(count);
    plate.mobility.resize(edges);
    workspace.surfaceKilograms.resize(edges);
    if (columns.basalDisplacementsMeters.size() != count ||
        !requestSurfaceTransfer(grid, network.edges, responses, columns.heightMeters,
                                network.densityKilogramsPerCubicMeter, network.gravityMetersPerSecondSquared, seconds,
                                workspace.surfaceKilograms, plate.mobility, plate.exchange)) {
        return false;
    }

    auto& basal = workspace.basalKilograms;
    basal.resize(edges);
    auto& exchange = plate.basalExchange;
    exchange.resize(count);
    const auto reference = referenceIsostasy(grid, network);
    const double density = reference.basalDensityKilogramsPerCubicMeter;
    const double gravity = reference.surfaceGravityMetersPerSecondSquared;
    const double weight = density * gravity;
    if (!(weight > 0.) || !std::isfinite(weight)) {
        return false;
    }
    for (std::size_t cell = 0; cell < count; ++cell) {
        const auto pressure =
            compensationPressurePascals(reference, columns.basalDisplacementsMeters[cell], columns.heightMeters[cell]);
        if (!pressure) {
            return false;
        }
        // H is the equivalent surface traction of the whole vertical
        // mode. Omitting it here would pump opposing fluxes forever in
        // the homogeneous limit, even with no basal displacement.
        const double support = columns.heightMeters[cell] - plate.exchange[cell].excessHeadMeters;
        const double supportedPressure = reference.surfaceDensityKilogramsPerCubicMeter * gravity * support;
        exchange[cell] = {.excessHeadMeters = (*pressure - supportedPressure) / weight};
    }
    const auto substrate = responses.last(2 * count).first(count);
    if (!requestNormalTransfer(grid, network.edges, substrate, density, gravity, seconds, exchange, basal, {})) {
        return false;
    }

    const double scaledDepth =
        grid.panelWidth * (reference.surfaceRadiusMeters - reference.basalRadiusMeters) / reference.surfaceRadiusMeters;
    const double basalShare = (1. + scaledDepth) * std::exp(-scaledDepth);
    for (std::size_t edge = 0; edge < edges; ++edge) {
        workspace.surfaceKilograms[edge] *= 1. - basalShare;
        plate.mobility[edge] *= 1. - basalShare;
        basal[edge] *= basalShare;
    }
    // With upper mass held fixed, every cubic metre crossing a basal
    // side moves the very same volume at the free surface.
    return limitSurfaceTransfer(grid, network.edges, columns.heightMeters, density, exchange, basal);
}

} // namespace derivean::simulation::planet
