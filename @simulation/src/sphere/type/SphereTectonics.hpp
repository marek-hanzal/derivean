#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstdint>
#include <vector>

namespace derivean::sim {

// Orthonormal 3x3 rotation matrix in SO(3) carrying a rigid continental block across S².
struct Mat3 {
    Vec3 r0{1.0, 0.0, 0.0};
    Vec3 r1{0.0, 1.0, 0.0};
    Vec3 r2{0.0, 0.0, 1.0};
};

// One jagged brittle fracture plane on S² shared with opposite sign by two rifted daughter blocks
// (exact broken-cookie jigsaw complement across an opening ocean basin!).
struct RiftCut {
    Vec3 axis{};          // unit normal to mean fracture great circle in rest frame
    Vec3 north{};         // unit tangent phi = 0 along fracture
    Vec3 east{};          // unit tangent phi = pi/2 along fracture
    double offset{};      // angular shift along axis (rad)
    double sign{1.0};     // +1 or -1 (exact opposite for sibling block)
    uint64_t crackSeed{}; // deterministic brittle fracture roughness & transform-step seed
    double bendAmp{};     // macro tectonic S-curve bend (rad)
    double stepAmp{};     // orthogonal transform-fault jog amplitude (rad)
    double roughAmp{};    // multi-scale jagged rock roughness (rad)
    double riftTime{};    // yr when fracture opened
};

// One accreted Archean craton shield lobe inside a composite proto-continent (non-circular, angular).
struct CratonLobe {
    Vec3 center{};        // unit direction in block's rest frame
    Vec3 majorAxis{};     // unit tangent direction of elongation
    double radius{};      // angular radius (rad)
    double aspect{1.0};   // elongation ratio >= 1
    double height{1.0};   // relative craton thickness weight (0.85..1.15)
    uint64_t lobeSeed{};  // jagged outer tectonic perimeter seed
    bool isBasin{false};  // shallow epicontinental craton sag (Hudson Bay / Baltic Sea style!)
};

// One rigid continental block / terrane rotating around its Euler pole on S² with zero Eulerian smearing.
struct CrustBlock {
    int32_t id{};
    Mat3 rot{};               // exact SO(3) orientation from rest frame to current world S²
    Vec3 omega{};             // current Euler rotation pole (rad/yr; v = omega x u * R)
    Vec3 restCenter{};        // approximate rest-frame centroid (unit vector)
    double restBoundRad{};    // tight bounding spherical cap radius in rest frame (rad)
    double areaFrac{};        // estimated fraction of sphere covered by this block
    double formedTime{};      // yr when block differentiated / cracked
    bool isMicro{false};      // rifted marginal island / microcontinent (Greenland, Madagascar, Britain...)
    std::vector<CratonLobe> lobes;
    std::vector<RiftCut> cuts;
};

// Tracks a pair of rifted sibling blocks so the active mid-ocean ridge mirrors their exact drifted centerline!
struct RiftSeam {
    int32_t blockA{-1};
    int32_t blockB{-1};
    RiftCut cut;              // shared fracture in the pre-rift rest frame (sign = +1)
    Vec3 spanCenter{};        // rest-frame center of the rifted segment
    double spanRadius{};      // angular extent along the fracture where continent actually split (rad)
    double openedTime{};      // yr when the rift opened
};

// Discrete volcanic island-arc chain or hotspot trail on oceanic crust.
struct OceanicArc {
    Vec3 center{};
    Vec3 dir{};               // tangent direction along arc / hotspot trail
    double lengthRad{};
    double curvature{};
    double widthRad{};
    double strength{};
    uint64_t arcSeed{};
    bool isHotspot{false};
};

// Full Lagrangian brittle-plate & terrane-accretion tectonic state persisted on SpherePlanet.
struct SphereTectonics {
    uint64_t seed{};
    bool nucleated{false};
    int majorRiftsDone{};
    int microRiftsDone{};
    double nextRiftTime{};
    std::vector<CrustBlock> blocks;
    std::vector<RiftSeam> seams;
    std::vector<OceanicArc> arcs;
};

} // namespace derivean::sim
