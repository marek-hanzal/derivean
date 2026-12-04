#pragma once

#include "geometry/type/Vec3.hpp"
#include "tectonics/type/StructuralFabric.hpp"

#include <cstdint>

namespace derivean::terrain {

// Authoritative L5 -> finer-layer structural and kinematic boundary-condition contract
// sampled at a unit direction on S^2 without smearing dual-edge faults by meanSpacing.
struct StructuralContract {
    geometry::Vec3 principalAxis{};          // unit tangent vector on S^2 (nematically interpolated strike)
    float anisotropy{};                      // 0..1 coherent directional structural anisotropy
    tectonics::BoundaryClass boundary{tectonics::BoundaryClass::None};
    tectonics::TectonicRegime regime{tectonics::TectonicRegime::Oceanic};
    float edgeThrowM{};                      // m signed cumulative dip-slip throw of nearest structural edge
    float edgeStrikeSlipM{};                 // m signed cumulative strike-slip displacement of nearest structural edge
    double signedEdgeDistanceM{};            // m signed geodesic distance to nearest local structural edge (+ left, - right)
    int32_t nearestEdge{-1};                 // dual-edge index into IcoGrid::edges within local triangle-vertex 1-ring (-1 if none)
    float peakBurialM{};                     // m peak burial depth experienced by current surface column
    float cumulativeExhumationM{};           // m integrated exhumed rock thickness
    tectonics::FaciesShare facies{};         // normalized coarse depositional facies weights
    float volcanicEdificeM{};                // m cumulative volcanic edifice/caldera relief footprint
    float coastalRetreatM{};                 // m cumulative wave-cut coastal retreat / shelf-break sharpening
    float iceThicknessM{};                   // m current grounded continental ice-sheet thickness
    float glacialOccupancyYears{};           // yr cumulative grounded ice-sheet occupancy duration
    float glacialFluxIntegralM2{};           // m^2 cumulative integrated ice flux / sliding work
};

} // namespace derivean::terrain
