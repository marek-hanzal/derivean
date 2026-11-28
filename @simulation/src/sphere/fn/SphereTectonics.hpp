#pragma once

#include "sphere/type/SpherePlanet.hpp"
#include "sphere/type/SphereTectonics.hpp"

#include <vector>

namespace derivean::sim {

class Workers;

// Isotropic sampling & SO(3) rigid-plate rotation helpers on S² (implemented in SphereShape.cpp).
Vec3 fibonacciDir(int idx, int total);
void tangentBasis(Vec3 axis, Vec3& north, Vec3& east);
Vec3 mulMat(const Mat3& m, Vec3 v);
Vec3 mulMatT(const Mat3& m, Vec3 v);
Mat3 composeMat(const Mat3& a, const Mat3& b);
Mat3 rodriguesMat(Vec3 omega, double dt);
Mat3 orthonormalizeMat(const Mat3& m);

// Exact signed angular distance (rad) in a block's material rest frame (>0 inside land, <0 outside).
double evalRiftSignedDist(const RiftCut& cut, Vec3 u0);
double evalBlockSignedDist(const CrustBlock& block, Vec3 u0);
double evalBlockBasin(const CrustBlock& block, Vec3 u0);
// 0..1 ancient intracontinental terrane-accretion suture belt (Urals / Appalachians / Carpathians)
// along the curved weld seams between distinct accreted craton lobes inside a continent.
double evalBlockSuture(const CrustBlock& block, Vec3 u0);

// Projects continental thermal blanketing & cold margin cooling onto the spectral mantle grid.
void projectTectonicFeedbackToMantle(const SpherePlanet& planet,
                                     std::vector<double>& blanketing,
                                     std::vector<double>& slabCooling);

// Advances Lagrangian brittle continental blocks, supercontinent rifting, rigid Euler-pole drift,
// continental collisions and emergent hotspot/subduction arcs by `dtYears`.
void stepSphereTectonics(SpherePlanet& planet, double dtYears);

// Rasterizes exact rigid blocks, jigsaw rift coasts, passive shelves, leading-edge cordilleras,
// collision sutures, mid-ocean ridges, subduction trenches, island arcs & Euler velocities onto IcoGrid
// while strictly closing the finite felsic/basalt rock ledger.
void rasterizeTectonicsToPlanet(SpherePlanet& planet, Workers* workers = nullptr);

} // namespace derivean::sim
