#pragma once

#include "geometry/type/Vec3.hpp"
#include "tectonics/type/GeologicalMemory.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::tectonics {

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

// Persistent per-cell structural fabric, multi-family fracture memory, stratigraphic stack,
// kinematic history, and true burial P-T record.
struct CellFabric {
    geometry::Vec3 principalAxis{};  // unit tangent vector on S^2 (dominant strike/fabric orientation)
    float anisotropy{};              // 0..1 dominant directional structural anisotropy (Vauchez et al. 1998; Tommasi & Vauchez 2001)
    float cumulativeThrustM{};       // m integrated convergent shortening/thrust slip
    float cumulativeNormalM{};       // m integrated extensional normal-fault slip
    float cumulativeStrikeSlipM{};   // m integrated transform strike-slip displacement
    float currentBurialM{};          // m instantaneous burial depth of reference surface column
    float peakBurialM{};             // m true historical maximum burial depth (monotone max of currentBurialM)
    float peakPressurePa{};          // Pa true historical maximum lithostatic pressure reached
    float peakTempK{288.0f};         // K true historical maximum temperature reached
    float cumulativeExhumationM{};   // m integrated rock thickness exhumed by erosion/tectonic unroofing
    float volcanicEdificeM{};        // m cumulative volcanic edifice/caldera relief footprint
    float coastalRetreatM{};         // m cumulative wave-cut coastal retreat / shelf-break sharpening
    BoundaryClass boundary{BoundaryClass::None};
    TectonicRegime regime{TectonicRegime::Oceanic};
    FaciesShare facies{};
    // Multi-family 3D structural & fracture sets (preserving orthogonal joint/bedding/shear sets).
    std::array<StructuralFamily, MaxStructuralFamilies> families{};
    uint8_t familyCount{};
    // Compact bottom-to-top conserved stratigraphic stack with explicit erosional truncation record.
    std::array<StratigraphicUnit, MaxStratigraphicUnits> strata{};
    uint8_t strataCount{};
    float erodedStrataTopM{};        // m cumulative stratigraphic thickness eroded off the top of this cell
    uint32_t truncatedUnitId{};      // regional unitId most recently eroded completely through (prevents regeneration)
    float truncatedAgeYears{-1.0f};  // yr lowest depositionAgeYears among completely eroded units (< 0 if none)
    bool operator==(const CellFabric&) const = default;
};

// Persistent per-dual-edge fault/boundary kinematics on TectonicGrid.
struct EdgeKinematics {
    float cumulativeThrowM{};        // m signed net vertical throw of hanging wall (+ reverse/up, - normal/down)
    float cumulativeStrikeSlipM{};   // m signed net strike-slip displacement along edge tangent
    float cumulativeThrustM{};       // m cumulative convergent shortening/reverse horizontal displacement (>= 0)
    float cumulativeNormalM{};       // m cumulative extensional/normal horizontal displacement (>= 0)
    float cumulativeStrikeSlipAbsM{};// m cumulative strike-slip displacement magnitude (>= 0)
    int8_t hangingWallSign{0};       // +1: edge.left is hanging wall, -1: edge.right is hanging wall, 0: unset
    BoundaryClass boundary{BoundaryClass::None};
    bool operator==(const EdgeKinematics&) const = default;
};

// Structural, advected-fault, and stratigraphic geological memory carried on TectonicsState.
struct StructuralFabric {
    std::vector<CellFabric> cells;
    std::vector<EdgeKinematics> edges;
    std::vector<AdvectedFault> faults;
    uint64_t nextFaultId{1};
    // Deterministic CSR spatial index from IcoGrid cell -> indices into `faults` (rebuilt on sync/advect/load).
    std::vector<int32_t> faultCellOffsets;
    std::vector<int32_t> faultCellIndices;
    bool operator==(const StructuralFabric&) const = default;
};

} // namespace derivean::tectonics
