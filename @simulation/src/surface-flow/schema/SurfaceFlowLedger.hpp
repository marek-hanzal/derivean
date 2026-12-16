#pragma once

#include <cstdint>

namespace derivean::simulation::surfaceFlow {

struct SurfaceFlowLedger {
    double initialMobileVolumeCubicMeters = 0.0;
    double finalMobileVolumeCubicMeters = 0.0;
    double initialTotalVolumeCubicMeters = 0.0;
    double finalTotalVolumeCubicMeters = 0.0;
    double boundaryVolumeFluxCubicMeters = 0.0;
    double volumeConservationResidualCubicMeters = 0.0;
    double relativeVolumeConservationError = 0.0;
    double massConservationResidualKilograms = 0.0;
    double relativeMassConservationError = 0.0;
    double maximumSubstepVolumeResidualCubicMeters = 0.0;
    double maximumSubstepMassResidualKilograms = 0.0;
    double availableLiquidDepthMeters = 0.0;
    double netSolidifiedVolumeCubicMeters = 0.0;
    double viscousDissipationEnergyJoules = 0.0;
    double radiatedEnergyJoules = 0.0;
    double absorbedSolarEnergyJoules = 0.0;
    double substrateConductionEnergyJoules = 0.0;
    double maximumUnitDischargeSquareMetersPerSecond = 0.0;
    double clippedTransferVolumeCubicMeters = 0.0;
    std::uint32_t substepCount = 0U;
    std::uint32_t linearSolverIterations = 0U;
};

} // namespace derivean::simulation::surfaceFlow
