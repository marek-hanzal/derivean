#pragma once

namespace derivean::simulation::crustEvolution {

// Lithostatic-pressure-partitioned crustal sublayers and sub-crustal thermal mantle lithosphere shared
// between Airy gravitational potential energy and Airy+Pratt planetary isostasy so both solvers evaluate
// the exact same physical column structure (Artyushkov 1973; Fleitout & Froidevaux 1982; Cloos 1993).
struct CrustColumnStratigraphy {
    double sedimentMassPerSquareMeter = 0.0;
    double buoyantFelsicMassPerSquareMeter = 0.0;
    double densifiedFelsicMassPerSquareMeter = 0.0;
    double shallowBasaltMassPerSquareMeter = 0.0;
    double densifiedBasaltMassPerSquareMeter = 0.0;
    double totalCrustMassPerSquareMeter = 0.0;

    double sedimentThicknessMeters = 0.0;
    double buoyantFelsicThicknessMeters = 0.0;
    double densifiedFelsicThicknessMeters = 0.0;
    double shallowBasaltThicknessMeters = 0.0;
    double densifiedBasaltThicknessMeters = 0.0;
    double effectiveCrustThicknessMeters = 0.0;

    double totalLithosphereThicknessMeters = 0.0;
    double subCrustMantleThicknessMeters = 0.0;
    double subCrustTemperatureDropKelvin = 0.0;
};

} // namespace derivean::simulation::crustEvolution
