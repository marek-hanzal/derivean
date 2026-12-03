#pragma once

#include "astronomy/type/Sky.hpp"
#include "water/type/WaveState.hpp"

#include <vector>

namespace derivean::water {

struct TideEstimate {
    double tideHeight{};      // m total sea-level shift (astroTide + barometricSurge)
    double barometricSurge{}; // m inverse barometer surge
    double springNeap{0.5};   // 0 (neap) .. 1 (spring)
};

// Both pressures are reduced to the weather datum. Return the signed difference at the water interface in Pa.
double waterSurfacePressureAnomaly(double reducedPressurePa, double referencePressurePa, double heightAboveDatumM);

// Volume-conserving Moon+Sun tide, static inverse barometer, and spring-neap factor.
TideEstimate computeTideEstimate(
    const astronomy::Sky& sky,
    geometry::Vec3 ecefObserver,
    double seaScale = 1.0,
    double pressureAnomalyPa = 0.0,
    double eqTideMean = 0.0);

WaterOptics computeWaterOptics(const WaterChemistry& chemistry, double windSpeed);

// Computes the authoritative astronomical tide (Moon + Sun degree-2/3 potential with IERS Love
// factor, coastal shelf amplification, and wet-ocean-mask mean `eqTideMean` subtracted to conserve
// global ocean volume), spring-neap lunar phase factor, and six linear directional wave components
// (2 distant-storm ocean swell bands + 4 fetch-limited JONSWAP wind-sea bands) on the positive group
// velocity branch of finite-depth dispersion with current.
WaveField computeWaveField(
    const astronomy::Sky& sky,
    geometry::Vec3 ecefObserver,
    double seaLevel,
    double windX,
    double windZ,
    double waveTime,
    double seaScale = 1.0,
    double pressureAnomalyPa = 0.0,
    double rainMmH = 0.0,
    const WaterChemistry& chemistry = {},
    double eqTideMean = 0.0,
    const WaveForcing& forcing = {});

// Preserve each carrier phase at one physical point, expressed in the previous and next
// ENU frames. The previous spectrum advances to next.time before the new parameters take effect.
void rebaseWaveField(WaveField& next, const WaveField& previous,
                     double previousX, double previousZ, double nextX, double nextZ);

// Constructs a radial dispersive wave impulse from event energy (Joules) and kind, ready to inject
// into oceans or inland lakes from splashes, landslides, earthquakes, or volcanic eruptions.
WaveImpulse makeWaveImpulse(geometry::Vec3 origin, double startTime, double energyJoules, WaveImpulseKind kind);

// Retires radial impulses whose wavefront has decayed below 2 mm amplitude everywhere.
void pruneWaveImpulses(std::vector<WaveImpulse>& impulses, double waveTime);

// Evaluates the authoritative wave height, normal, surface orbital velocity, and breaking
// intensity at local ENU coordinates (x, z) over water depth `bedDepth` (m). Set `isOcean = false`
// for inland lakes (omits tide and ocean swell, scales wind fetch, and keeps local impulses).
// Zero lake fetch leaves only explicit surface disturbances.
WaveSample sampleWaveField(
    const WaveField& field,
    double x,
    double z,
    double bedDepth,
    bool isOcean = true,
    double lakeFetch = 0.34,
    const WaterFlowGrid* localFlow = nullptr);

} // namespace derivean::water
