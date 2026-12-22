#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"

#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

simulation::surfaceFlow::SurfaceFlowLedger aggregateSpatialTileLedgers(
    std::span<const simulation::surfaceFlow::SurfaceFlowLedger> tileLedgers,
    std::uint32_t linearSolverIterations) noexcept {
    if (tileLedgers.empty()) {
        return {};
    }
    world::CompensatedSum initialMobileSum{};
    world::CompensatedSum finalMobileSum{};
    world::CompensatedSum initialTotalSum{};
    world::CompensatedSum finalTotalSum{};
    world::CompensatedSum boundarySum{};
    world::CompensatedSum solidifiedSum{};
    world::CompensatedSum viscousSum{};
    world::CompensatedSum radiatedSum{};
    world::CompensatedSum solarSum{};
    world::CompensatedSum conductionSum{};
    world::CompensatedSum availableDepthSum{};
    double maximumUnitDischarge = 0.0;
    for (const auto& ledger : tileLedgers) {
        world::accumulate(initialMobileSum, ledger.initialMobileVolumeCubicMeters);
        world::accumulate(finalMobileSum, ledger.finalMobileVolumeCubicMeters);
        world::accumulate(initialTotalSum, ledger.initialTotalVolumeCubicMeters);
        world::accumulate(finalTotalSum, ledger.finalTotalVolumeCubicMeters);
        world::accumulate(boundarySum, ledger.boundaryVolumeFluxCubicMeters);
        world::accumulate(solidifiedSum, ledger.netSolidifiedVolumeCubicMeters);
        world::accumulate(viscousSum, ledger.viscousDissipationEnergyJoules);
        world::accumulate(radiatedSum, ledger.radiatedEnergyJoules);
        world::accumulate(solarSum, ledger.absorbedSolarEnergyJoules);
        world::accumulate(conductionSum, ledger.substrateConductionEnergyJoules);
        world::accumulate(availableDepthSum, ledger.availableLiquidDepthMeters);
        maximumUnitDischarge = std::max(maximumUnitDischarge, ledger.maximumUnitDischargeSquareMetersPerSecond);
    }
    const double initialTotal = world::combined(initialTotalSum);
    const double finalTotal = world::combined(finalTotalSum);
    const double totalBoundary = world::combined(boundarySum);
    const double volumeResidual = (finalTotal - initialTotal) - totalBoundary;
    const double volumeScale = std::max({std::abs(initialTotal), std::abs(finalTotal), std::abs(totalBoundary), 1.0});
    return simulation::surfaceFlow::SurfaceFlowLedger{
        .initialMobileVolumeCubicMeters = world::combined(initialMobileSum),
        .finalMobileVolumeCubicMeters = world::combined(finalMobileSum),
        .initialTotalVolumeCubicMeters = initialTotal,
        .finalTotalVolumeCubicMeters = finalTotal,
        .boundaryVolumeFluxCubicMeters = totalBoundary,
        .volumeConservationResidualCubicMeters = volumeResidual,
        .relativeVolumeConservationError = std::abs(volumeResidual) / volumeScale,
        .maximumSubstepVolumeResidualCubicMeters = std::abs(volumeResidual),
        .availableLiquidDepthMeters = world::combined(availableDepthSum) / static_cast<double>(tileLedgers.size()),
        .netSolidifiedVolumeCubicMeters = world::combined(solidifiedSum),
        .viscousDissipationEnergyJoules = world::combined(viscousSum),
        .radiatedEnergyJoules = world::combined(radiatedSum),
        .absorbedSolarEnergyJoules = world::combined(solarSum),
        .substrateConductionEnergyJoules = world::combined(conductionSum),
        .maximumUnitDischargeSquareMetersPerSecond = maximumUnitDischarge,
        .substepCount = 1U,
        .linearSolverIterations = linearSolverIterations,
    };
}

} // namespace derivean::engine::surfaceFlowPatch
