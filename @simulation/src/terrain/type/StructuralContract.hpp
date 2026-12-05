#pragma once

#include "geometry/type/Vec3.hpp"
#include "tectonics/type/StructuralFabric.hpp"

#include <array>
#include <cstdint>

namespace derivean::terrain {

// Authoritative TectonicGrid -> finer-layer geological memory contract sampled at a unit
// direction on S^2: multi-family 3D structural/fracture sets, material-advected faults,
// compact persistent stratigraphic units, true burial P-T, and glacial history.
struct StructuralContract {
    geometry::Vec3 principalAxis{};          // unit tangent vector on S^2 (dominant strike)
    float anisotropy{};                      // 0..1 dominant directional structural anisotropy
    std::array<tectonics::StructuralFamily, tectonics::MaxStructuralFamilies> families{};
    uint8_t familyCount{};
    tectonics::BoundaryClass boundary{tectonics::BoundaryClass::None};
    tectonics::TectonicRegime regime{tectonics::TectonicRegime::Oceanic};
    uint64_t faultId{};                      // persistent advected fault ID (0 if static edge or none)
    geometry::Vec3 faultStrike{};            // unit tangent strike vector of nearest fault on S^2
    float faultDipRad{};                     // rad 3D dip angle of nearest fault plane
    bool faultActive{};                      // true while nearest fault is actively slipping
    float edgeThrowM{};                      // m signed net vertical throw of nearest fault/edge (+ hanging wall up/reverse, - down/normal)
    float edgeStrikeSlipM{};                 // m signed net strike-slip displacement of nearest fault/edge
    float edgeThrustM{};                     // m cumulative shortening/reverse displacement on nearest fault/edge
    float edgeNormalM{};                     // m cumulative extension/normal displacement on nearest fault/edge
    float edgeStrikeSlipAbsM{};              // m cumulative strike-slip displacement magnitude on nearest fault/edge
    double signedEdgeDistanceM{};            // m signed geodesic distance to nearest fault/edge (+ hanging wall, - footwall)
    int32_t nearestEdge{-1};                 // dual-edge index into IcoGrid::edges (-1 if advected off-edge or none)
    float cumulativeThrustM{};               // m cell-integrated convergent shortening/thrust displacement
    float cumulativeNormalM{};               // m cell-integrated extensional/normal displacement
    float cumulativeStrikeSlipM{};           // m cell-integrated strike-slip displacement magnitude
    float currentBurialM{};                  // m current burial depth of surface column
    float peakBurialM{};                     // m true historical maximum burial depth
    float peakPressurePa{};                  // Pa true historical maximum lithostatic pressure
    float peakTempK{288.0f};                 // K true historical maximum temperature
    float cumulativeExhumationM{};           // m integrated exhumed rock thickness
    tectonics::FaciesShare facies{};         // normalized coarse depositional facies weights
    std::array<tectonics::StratigraphicUnit, tectonics::MaxStratigraphicUnits> strata{};
    uint8_t strataCount{};
    float erodedStrataTopM{};                // m cumulative eroded stratigraphic overburden
    uint32_t truncatedUnitId{};              // most recently eroded-through regional unit ID
    float surfaceCompetence{0.75f};          // 0..1 erosion resistance of exposed top unit
    float maxCompetenceContrast{};           // 0..1 max competence jump across adjacent units (knickpoint/cliff driver)
    float volcanicEdificeM{};                // m cumulative volcanic edifice/caldera relief footprint
    float coastalRetreatM{};                 // m cumulative wave-cut coastal retreat / shelf-break sharpening
    float iceThicknessM{};                   // m current grounded continental ice-sheet thickness
    float glacialOccupancyYears{};           // yr cumulative grounded ice-sheet occupancy duration
    float glacialFluxIntegralM2{};           // m^2 cumulative integrated ice flux / sliding work
    geometry::Vec3 glacialFlowDirection{};   // unit tangent paleoglacial flow azimuth on S^2 (survives melt)
};

} // namespace derivean::terrain
