#pragma once

#include "geometry/type/Vec3.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <vector>

namespace derivean::sim {

// Rigid lithospheric plate covering both continental blocks (mixed plates) and pure oceanic basins
// so the entire sphere S² is partitioned into a 100% closed global network of triple junctions.
struct GlobalPlate {
    Vec3 center{};            // unit ECEF centre of the plate
    Vec3 omega{};             // rad/yr rigid Euler rotation vector on S²
    int blockIndex{-1};       // index into SphereTectonics::blocks (-1 for pure oceanic plate)
    double weight{1.0};       // angular radius bias so large cratons keep realistic ocean shelves
    Vec3 blockWorldCenter{};  // cached mulMat(blk.rot, blk.restCenter) for O(1) plateScore rejection
    double blockCosBound{2.0};// cached cos(min(pi, blk.restBoundRad + 0.08))
};

struct PlateBoundarySample {
    int plateA{-1};
    int plateB{-1};
    double margin{};     // >= 0 continuous angular distance to nearest plate boundary (0 right on the fault!)
    double convergence{};// m/yr signed closing speed (>0 convergent trench/collision, <0 divergent ridge/rift)
    double shear{};      // m/yr tangential transform slip speed (>= 0)
    double kind{};       // [-1 convergent .. 0 transform .. +1 divergent]
    bool overriding{};   // true if plateA is the buoyant/overriding side of a convergent subduction zone
};

// Builds the closed global set of ~8-12 rigid lithospheric plates from active continental blocks
// plus farthest-point oceanic plates driven by mantle convection.
std::vector<GlobalPlate> buildGlobalPlates(const SpherePlanet& planet);

// Evaluates the continuous domain-warped plate mosaic at unit direction `u` on S².
// `margin == 0` forms a mathematically closed global graph of ridges, trenches, sutures & transform faults.
PlateBoundarySample sampleGlobalPlate(const SpherePlanet& planet,
                                      const std::vector<GlobalPlate>& plates,
                                      Vec3 u);

} // namespace derivean::sim
