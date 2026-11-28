#pragma once

#include "astronomy/type/Sky.hpp"
#include "water/type/WaveState.hpp"

#include <vector>

namespace derivean::sim {

// Computes the authoritative astronomical tide (Moon + Sun degree-2/3 potential with IERS Love
// factor, coastal shelf amplification, and wet-ocean-mask mean `eqTideMean` subtracted to conserve
// global ocean volume), spring-neap lunar phase factor, and 6 wind-driven Pierson-Moskowitz /
// JONSWAP Gerstner wave components for the local ENU frame. `pressurePa` is MSL synoptic pressure.
WaveField computeWaveField(
    const Sky& sky,
    Vec3 ecefObserver,
    double seaLevel,
    double windX,
    double windZ,
    double waveTime,
    double seaScale = 1.0,
    double pressurePa = 101325.0,
    double rainMmH = 0.0,
    const WaterChemistry& chemistry = {},
    double eqTideMean = 0.0);

// Constructs a radial dispersive wave impulse from event energy (Joules) and kind, ready to inject
// into oceans or inland lakes from splashes, landslides, earthquakes, or volcanic eruptions.
WaveImpulse makeWaveImpulse(Vec3 origin, double startTime, double energyJoules, WaveImpulseKind kind);

// Retires radial impulses whose wavefront has decayed below 2 mm amplitude everywhere.
void pruneWaveImpulses(std::vector<WaveImpulse>& impulses, double waveTime);

// Evaluates the authoritative 3D wave displacement, normal, surface orbital velocity, and breaking
// intensity at local ENU coordinates (x, z) over water depth `bedDepth` (m). Set `isOcean = false`
// for inland lakes (removes ocean tide and reduces wind fetch while preserving full impulse waves).
WaveSample sampleWaveField(
    const WaveField& field,
    double x,
    double z,
    double bedDepth,
    bool isOcean = true,
    double lakeFetch = 0.34);

} // namespace derivean::sim
