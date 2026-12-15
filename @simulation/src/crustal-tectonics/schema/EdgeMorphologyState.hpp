#pragma once

namespace derivean::simulation::crustalTectonics {

// Persistent per-Voronoi-edge accumulated fault shortening, extension, shear offset, and recorded Anderson dip.
struct EdgeMorphologyState {
    double cumulativeThrustShorteningMeters = 0.0;
    double cumulativeRiftExtensionMeters = 0.0;
    double cumulativeStrikeSlipOffsetMeters = 0.0;
    double dominantFaultDipRadians = 0.0;

    bool operator==(const EdgeMorphologyState&) const = default;
};

} // namespace derivean::simulation::crustalTectonics
