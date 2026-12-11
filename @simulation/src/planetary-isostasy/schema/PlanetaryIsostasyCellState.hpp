#pragma once

namespace derivean::simulation::planetaryIsostasy {

// Authoritative per-cell planetary elevation and physical isostatic decomposition (SI metres).
// surfaceElevationMeters is measured relative to the thin-shell volume-conserving zero-mean planetary sphere
// (R = 6,371 km, pre-ocean solid-surface datum) and evolves via unconditional asthenospheric viscoelastic relaxation
// toward equilibriumElevationMeters.
struct PlanetaryIsostasyCellState {
    double surfaceElevationMeters = 0.0;
    double equilibriumElevationMeters = 0.0;
    double airyCrustalBuoyancyMeters = 0.0;
    double thermalPrattSubsidenceMeters = 0.0;
    double dynamicTopographyMeters = 0.0;
    double trenchFlexureMeters = 0.0;
    // Effective pressure-compacted crustal column thickness below the solid surface [m].
    // Moho elevation relative to the planetary zero-mean datum is (surfaceElevationMeters - mohoDepthMeters).
    double mohoDepthMeters = 0.0;
    double isostaticAdjustmentRateMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::planetaryIsostasy
