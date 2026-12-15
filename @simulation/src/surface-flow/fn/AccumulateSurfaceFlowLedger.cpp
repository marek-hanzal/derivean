#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"

#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::surfaceFlow {

SurfaceFlowLedger combineSurfaceFlowLedgers(std::span<const SurfaceFlowLedger> substepLedgers) noexcept {
    if (substepLedgers.empty()) {
        return {};
    }

    world::CompensatedSum boundaryVolumeSum{};
    world::CompensatedSum massResidualSum{};
    world::CompensatedSum netSolidifiedSum{};
    world::CompensatedSum viscousDissipationSum{};
    world::CompensatedSum radiatedEnergySum{};
    world::CompensatedSum absorbedSolarSum{};
    world::CompensatedSum substrateConductionSum{};

    double maximumSubstepVolumeResidual = 0.0;
    double maximumSubstepMassResidual = 0.0;
    double maximumRelativeMassError = 0.0;
    double maximumUnitDischarge = 0.0;
    double availableLiquidDepth = 0.0;
    std::uint32_t totalSubsteps = 0U;
    std::uint32_t totalLinearIterations = 0U;

    for (const auto& substep : substepLedgers) {
        world::accumulate(boundaryVolumeSum, substep.boundaryVolumeFluxCubicMeters);
        world::accumulate(massResidualSum, substep.massConservationResidualKilograms);
        world::accumulate(netSolidifiedSum, substep.netSolidifiedVolumeCubicMeters);
        world::accumulate(viscousDissipationSum, substep.viscousDissipationEnergyJoules);
        world::accumulate(radiatedEnergySum, substep.radiatedEnergyJoules);
        world::accumulate(absorbedSolarSum, substep.absorbedSolarEnergyJoules);
        world::accumulate(substrateConductionSum, substep.substrateConductionEnergyJoules);

        const double substepVolumeResidual = std::max(std::abs(substep.volumeConservationResidualCubicMeters),
                                                      substep.maximumSubstepVolumeResidualCubicMeters);
        const double substepMassResidual =
            std::max(std::abs(substep.massConservationResidualKilograms), substep.maximumSubstepMassResidualKilograms);
        maximumSubstepVolumeResidual = std::max(maximumSubstepVolumeResidual, substepVolumeResidual);
        maximumSubstepMassResidual = std::max(maximumSubstepMassResidual, substepMassResidual);
        maximumRelativeMassError = std::max(maximumRelativeMassError, substep.relativeMassConservationError);
        maximumUnitDischarge = std::max(maximumUnitDischarge, substep.maximumUnitDischargeSquareMetersPerSecond);
        if (substep.availableLiquidDepthMeters > 0.0) {
            availableLiquidDepth = substep.availableLiquidDepthMeters;
        }
        totalSubsteps += substep.substepCount > 0U ? substep.substepCount : 1U;
        totalLinearIterations += substep.linearSolverIterations;
    }

    const auto& first = substepLedgers.front();
    const auto& last = substepLedgers.back();
    const double totalBoundaryVolumeFlux = world::combined(boundaryVolumeSum);
    const double fullIntervalVolumeResidual =
        (last.finalTotalVolumeCubicMeters - first.initialTotalVolumeCubicMeters) - totalBoundaryVolumeFlux;
    const double volumeScale =
        std::max({std::abs(first.initialTotalVolumeCubicMeters), std::abs(last.finalTotalVolumeCubicMeters),
                  std::abs(totalBoundaryVolumeFlux), 1.0});

    return SurfaceFlowLedger{
        .initialMobileVolumeCubicMeters = first.initialMobileVolumeCubicMeters,
        .finalMobileVolumeCubicMeters = last.finalMobileVolumeCubicMeters,
        .initialTotalVolumeCubicMeters = first.initialTotalVolumeCubicMeters,
        .finalTotalVolumeCubicMeters = last.finalTotalVolumeCubicMeters,
        .boundaryVolumeFluxCubicMeters = totalBoundaryVolumeFlux,
        .volumeConservationResidualCubicMeters = fullIntervalVolumeResidual,
        .relativeVolumeConservationError = std::abs(fullIntervalVolumeResidual) / volumeScale,
        .massConservationResidualKilograms = world::combined(massResidualSum),
        .relativeMassConservationError = maximumRelativeMassError,
        .maximumSubstepVolumeResidualCubicMeters = maximumSubstepVolumeResidual,
        .maximumSubstepMassResidualKilograms = maximumSubstepMassResidual,
        .availableLiquidDepthMeters = availableLiquidDepth,
        .netSolidifiedVolumeCubicMeters = world::combined(netSolidifiedSum),
        .viscousDissipationEnergyJoules = world::combined(viscousDissipationSum),
        .radiatedEnergyJoules = world::combined(radiatedEnergySum),
        .absorbedSolarEnergyJoules = world::combined(absorbedSolarSum),
        .substrateConductionEnergyJoules = world::combined(substrateConductionSum),
        .maximumUnitDischargeSquareMetersPerSecond = maximumUnitDischarge,
        .substepCount = totalSubsteps,
        .linearSolverIterations = totalLinearIterations,
    };
}

void appendSurfaceFlowLedger(SurfaceFlowLedger& cumulativeLedger, const SurfaceFlowLedger& intervalLedger) noexcept {
    if (intervalLedger.substepCount == 0U && intervalLedger.linearSolverIterations == 0U &&
        intervalLedger.initialTotalVolumeCubicMeters == 0.0 && intervalLedger.finalTotalVolumeCubicMeters == 0.0) {
        return;
    }
    if (cumulativeLedger.substepCount == 0U) {
        cumulativeLedger = intervalLedger;
        return;
    }
    const std::array<SurfaceFlowLedger, 2> pair{cumulativeLedger, intervalLedger};
    cumulativeLedger = combineSurfaceFlowLedgers(pair);
}

} // namespace derivean::simulation::surfaceFlow
