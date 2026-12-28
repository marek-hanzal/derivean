#pragma once

namespace derivean::engine::stratifiedDaytimeCoupling {

// Mass-exchange telemetry emitted by one porous-surface coupling stage.
struct PorousSurfaceCouplingDiagnostics {
    double infiltratedRainfallFluidMassKilograms = 0.0;
    double infiltratedSurfaceFlowFluidMassKilograms = 0.0;
    double lateralBankImbibedFluidMassKilograms = 0.0;
    double springDischargedFluidMassKilograms = 0.0;
    double springMouthPrecipitatedSolidMassKilograms = 0.0;
    double springMouthSolidifiedFluidMassKilograms = 0.0;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
