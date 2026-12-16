#pragma once

namespace derivean::simulation::crustalTectonics {

// Purely local continuum inputs for Lister & Kerr (1991) buoyant dike rupture and conduit opening.
// Deliberately excludes post-computation diagnostic labels (FaultRegime) and global planetary statistics.
struct LocalBuoyantMeltConduitInputs {
    double horizontalDivergencePerSecond = 0.0;
    double shearStrainRatePerSecond = 0.0;
    double drivingStressPascals = 0.0;
    double yieldStressPascals = 0.0;
    double dikeBarrierStrengthPascals = 0.0;
    double cohesionPascals = 0.0;
    double accumulatedPlasticStrain = 0.0;
    double magmaOverpressurePascals = 0.0;
    double dynamicUpwellingPressurePascals = 0.0;
};

// Evaluates smooth C^1 volcanic conduit transmittance in [0, 1] strictly from local magma overpressure
// versus stress- and damage-modulated local lithospheric rupture strength (Lister & Kerr 1991; Rubin 1995).
[[nodiscard]] double computeBuoyantMeltConduitTransmittance(const LocalBuoyantMeltConduitInputs& inputs) noexcept;

} // namespace derivean::simulation::crustalTectonics
