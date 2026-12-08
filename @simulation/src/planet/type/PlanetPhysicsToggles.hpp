#pragma once

namespace derivean::simulation::planet {

// Modular experiment isolation switches for same-seed A/B planetary geodynamics runs (#95).
// Allows toggling Exp A (cooling & conductive lid), Exp B (2-layer Rayleigh-Benard mantle convection & plumes),
// and Exp E0 (emergent magmatic differentiation & Airy/thermal isostatic topography) independently on the same seed.
struct PlanetPhysicsToggles {
    bool enableCoolingAndConductiveCrust = true;   // Exp A (Slice 4.1)
    bool enableMantleConvectionAndPlumes = true;   // Exp B (Slice 4.2b)
    bool enableDifferentiationAndIsostasy = true;  // Exp E0 (Slice 4.3)
    bool enableSurfaceOceanCondensation = false;   // Reserved for Slice 6.2 (explicitly off in Slice 4-5)
    bool enablePlanetaryAtmosphere = false;        // Epic #380 / #383: 2-layer dry planetary atmosphere (off by default to preserve vacuum #95 A/B suites)
};

} // namespace derivean::simulation::planet
