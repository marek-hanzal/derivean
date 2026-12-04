#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstdint>
#include <vector>

namespace derivean::tectonics {

// Authoritative L5 plate-boundary and structural-discontinuity classification.
enum class BoundaryClass : uint8_t {
    None = 0,
    Rift,
    Suture,
    ActiveTrench,
    PassiveMargin,
    Transform,
    PullApart,
};

// Active tectonic regime of a Voronoi column, decoupled from raw lithologic thickness
// and long-term cratonic keel stability (Jordan 1978; Bird 1998; Lee et al. 2011).
enum class TectonicRegime : uint8_t {
    Oceanic = 0,
    StableInterior,
    PassiveMargin,
    ActiveRift,
    VolcanicArc,
    CollisionalOrogen,
    TransformBelt,
};

// Normalized coarse depositional facies weights compatible with finer-layer stratigraphy (#20).
struct FaciesShare {
    float marineCarbonate{};
    float marineClastic{};
    float forelandFlyschMolasse{};
    float riftLacustrineEvaporite{};
    float volcanicEdifice{};
    bool operator==(const FaciesShare&) const = default;
};

// Persistent per-cell structural fabric, kinematic history, and depositional context on L5.
struct CellFabric {
    geometry::Vec3 principalAxis{};  // unit tangent vector on S^2 (strike/fabric orientation)
    float anisotropy{};              // 0..1 directional structural anisotropy (Vauchez et al. 1998; Tommasi & Vauchez 2001)
    float cumulativeThrustM{};       // m integrated convergent shortening/thrust slip
    float cumulativeNormalM{};       // m integrated extensional normal-fault slip
    float cumulativeStrikeSlipM{};   // m integrated transform strike-slip displacement
    float peakBurialM{};             // m peak burial depth experienced by current surface column
    float cumulativeExhumationM{};   // m integrated rock thickness exhumed by erosion/tectonic unroofing
    float volcanicEdificeM{};        // m cumulative volcanic edifice/caldera relief footprint
    float coastalRetreatM{};         // m cumulative wave-cut coastal retreat / shelf-break sharpening
    BoundaryClass boundary{BoundaryClass::None};
    TectonicRegime regime{TectonicRegime::Oceanic};
    FaciesShare facies{};
};

// Persistent per-dual-edge fault/boundary kinematics on L5.
struct EdgeKinematics {
    float cumulativeThrowM{};        // m signed cumulative dip-slip throw (+: left hanging wall/uplifted, -: right)
    float cumulativeStrikeSlipM{};   // m signed cumulative strike-slip displacement along edge tangent
    BoundaryClass boundary{BoundaryClass::None};
    bool operator==(const EdgeKinematics&) const = default;
};

// L5 structural and kinematic state carried on TectonicsState and consumed by finer layers.
struct StructuralFabric {
    std::vector<CellFabric> cells;
    std::vector<EdgeKinematics> edges;
};

} // namespace derivean::tectonics
