#pragma once

namespace derivean::simulation::columnAeolian {

// Global subaerial solid-angle weighting and explicit parabolic stability rate from one surface-property sweep.
struct AeolianSurfacePropertiesSummary {
    double subaerialSolidAngleFraction = 0.0;
    double maximumFluxRatePerSecond = 0.0;
};

} // namespace derivean::simulation::columnAeolian
