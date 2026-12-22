#pragma once

namespace derivean::engine::surfaceFlowPatch {

struct StripThermalLedgerAccumulators {
    double finalMobileVolumeCubicMeters = 0.0;
    double finalTotalVolumeCubicMeters = 0.0;
    double outerBoundaryVolumeCubicMeters = 0.0;
    double viscousHeatingJoules = 0.0;
    double radiatedEnergyJoules = 0.0;
    double absorbedSolarEnergyJoules = 0.0;
    double substrateConductionEnergyJoules = 0.0;
    double netSolidifiedVolumeCubicMeters = 0.0;
};

} // namespace derivean::engine::surfaceFlowPatch
