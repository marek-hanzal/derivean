#pragma once

#include "geometry/type/Vec3.hpp"
#include "planet/type/Planet.hpp"

#include <cstdint>

namespace derivean::sim {

// Multi-scale geomorphological relief and exact tangent-plane slope evaluated seam-free on S².
struct SphereReliefSample {
    double offset{};   // m height added to macro elevation
    double slope{};    // dimensionless tangent slope |∇h| in m/m (= tan(angle))
    double valley{};   // 0..1 fluvial valley / canyon floor index
    double ridge{};    // 0..1 sharp crest / alpine arête index
    double cliff{};    // 0..1 coastal bluff / sedimentary escarpment intensity
    double dune{};     // 0..1 active arid sand dune cover
};

struct SphereReliefInput {
    uint64_t seed{};
    Vec3 unitDir{};
    double macroAboveSea{};   // m macro elevation relative to seaLevel
    Vec3 macroGrad{};         // dimensionless tangent-plane macro slope vector (m/m)
    double orogenWeight{};    // 0..1 tectonic orogen membership
    double arcWeight{};       // 0..1 volcanic island-arc membership
    double cratonWeight{};    // 0..1 continuous barycentric craton membership
    double precip{};          // m/yr mean precipitation
    double temp{};            // K mean annual temperature
    double filterMeters{};    // m spatial low-pass footprint (0 = full detail; >0 = Nyquist LOD mip-filter)
    double divergence{};      // 1/yr plate divergence (>0 extensional rift, <0 convergent subduction)
    double strainRate{};      // 1/yr tectonic shear/fault strain-rate invariant ε̇_II
    double crustThickness{};  // m felsic continental crust thickness (identifies submerged shelves & basins)
    bool oceanConnected{true};// false inside landlocked continental interiors (dry sub-sea basins & canyons!)
    double magmaFraction{0.0};// 0..1 surface molten fraction (liquid magma ocean cannot sustain rigid cliffs/canyons)
    double erosionMaturity{1.0}; // 0..1 accumulated fluvial/sedimentary erosion maturity
};

// Shared tilted 3D stratigraphic bedding warp (m) used by both sedimentary terraces and cliff rock strata
// so landform benches and exposed rock layers stay geologically locked with zero periodic moiré beating.
double sphereStrataWarp(uint64_t seed, Vec3 unitDir);

// Synthesizes multi-scale domain-warped landforms (bays, coastal cliffs vs beaches, eroded ridged
// mountains with Quilez derivative weighting, branching V-valleys, sedimentary terraces & sand dunes)
// with analytic derivatives in ℝ³ (zero finite-difference overhead, zero seams across S²).
SphereReliefSample sampleSphereRelief(const SphereReliefInput& in);

} // namespace derivean::sim
