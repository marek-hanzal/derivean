#pragma once

namespace derivean::engine::stratifiedDaytimeCoupling {

// Entrainment, in-tile transport, and export telemetry emitted by one aerodynamic deflation stage.
struct AerodynamicDeflationDiagnostics {
    double deflatedSolidMassKilograms = 0.0;
    double transportedInTileSolidMassKilograms = 0.0;
    double exportedBoundarySolidMassKilograms = 0.0;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
