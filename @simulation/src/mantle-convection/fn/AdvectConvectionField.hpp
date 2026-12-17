#pragma once

#include "mantle-convection/schema/ConvectionNetwork.hpp"
#include "mantle-convection/schema/MantleConvectionConfiguration.hpp"
#include "matter/schema/MaterialFields.hpp"

#include <cstdint>
#include <expected>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::mantleConvection {

struct ConvectionAdvectionSummary {
    double viscousDissipationEnergyJoules = 0.0;
    double adiabaticAdvectionWorkJoules = 0.0;
    double advectionEnergyResidualJoules = 0.0;
    double convectiveHeatTransportWatts = 0.0;
    double realizedVelocityScaleFactor = 1.0;
    double clippedMassTransferKilograms = 0.0;
    std::vector<double> columnConvectiveHeatFluxWattsPerSquareMeter;
    std::uint32_t substepCount = 0U;
    bool massTransferred = false;
};

// Estimates instantaneous pre-advection vertical convective heat flux [W/m^2] per column directly from the solved
// divergence-free face fluxes so lithospheric stress sees consistent step-t convective heat flux.
[[nodiscard]] std::vector<double> estimateInstantaneousColumnConvectiveHeatFluxes(const world::MaterialFields& fields,
                                                                                  const ConvectionNetwork& network);

// Conservatively advects every conserved species mass and internal energy across all internal
// radial and lateral faces using CFL-limited paired upwind fluxes, and deposits mesh-consistent
// discrete Darcy viscous dissipation plus radial adiabatic decompression/compression work.
[[nodiscard]] std::expected<ConvectionAdvectionSummary, std::string> advectConvectionField(
    world::MaterialFields& fields, const ConvectionNetwork& network, double durationSeconds,
    const MantleConvectionConfiguration& configuration, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::mantleConvection
