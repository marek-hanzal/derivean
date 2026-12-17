#pragma once

namespace derivean::simulation::radialMechanics {

// Pressure-invariant per-species EOS properties precomputed once before multi-substep radial settling.
struct PrecomputedSpeciesPressure {
    double solidusKelvin = 0.0;
    double liquidusKelvin = 0.0;
    double compressionLogarithm = 0.0;
    double coldCompressionFactor = 1.0;
};

} // namespace derivean::simulation::radialMechanics
