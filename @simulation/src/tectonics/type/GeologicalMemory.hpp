#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::tectonics {

inline constexpr std::size_t MaxStructuralFamilies = 4;
inline constexpr std::size_t MaxStratigraphicUnits = 6;

// Authoritative plate-boundary and structural-discontinuity classification.
enum class BoundaryClass : uint8_t {
    None = 0,
    Rift,
    Suture,
    ActiveTrench,
    PassiveMargin,
    Transform,
    PullApart,
};

// Physical origin of a directional structural / fracture family (Pollard & Aydin 1988;
// Anderson 1951; Vauchez et al. 1998).
enum class StructuralFamilyKind : uint8_t {
    Bedding = 0,
    JointSet,
    Foliation,
    ShearZone,
    FaultCleavage,
};

inline bool vec3BitEqual(geometry::Vec3 a, geometry::Vec3 b) noexcept {
    return a.x == b.x && a.y == b.y && a.z == b.z;
}

// One persistent 3D structural or fracture family preserved without collapsing orthogonal sets.
struct StructuralFamily {
    geometry::Vec3 strikeAxis{};     // unit tangent vector on S^2 (nematic +/- strike axis)
    float dipRad{};                  // rad 3D dip angle in [0, pi/2] (0 = horizontal, pi/2 = vertical)
    float dipAzimuthSign{1.0f};      // +1 or -1 selecting dip direction = dipAzimuthSign * (u x strikeAxis)
    float intensity{};               // 0..1 fabric/fracture intensity (density & mechanical prominence)
    float spacingM{10.0f};           // m characteristic spacing between joints, beds, or foliation planes
    float continuity{0.5f};          // 0..1 persistence/continuity of discontinuities across rock mass
    float competenceContrast{};      // 0..1 differential mechanical competence across the family
    float phaseAgeYears{};           // yr planet age of the deformation/depositional phase
    StructuralFamilyKind kind{StructuralFamilyKind::Foliation};
    bool operator==(const StructuralFamily& o) const noexcept {
        return vec3BitEqual(strikeAxis, o.strikeAxis) && dipRad == o.dipRad
            && dipAzimuthSign == o.dipAzimuthSign && intensity == o.intensity
            && spacingM == o.spacingM && continuity == o.continuity
            && competenceContrast == o.competenceContrast && phaseAgeYears == o.phaseAgeYears
            && kind == o.kind;
    }
};

// Material-advected fault segment traveling rigidly with crust on S^2.
struct AdvectedFault {
    uint64_t id{};                   // deterministic persistent fault identity
    geometry::Vec3 pA{};             // unit vector on S^2 for arc endpoint A
    geometry::Vec3 pB{};             // unit vector on S^2 for arc endpoint B
    geometry::Vec3 hangNormal{};     // unit tangent at arc midpoint pointing toward the physical hanging wall
    float cumulativeThrowM{};        // m signed net vertical throw of hanging wall (+ reverse/up, - normal/down)
    float cumulativeStrikeSlipM{};   // m signed net strike-slip displacement along strike
    float cumulativeThrustM{};       // m cumulative convergent shortening/reverse horizontal displacement (>= 0)
    float cumulativeNormalM{};       // m cumulative extensional/normal horizontal displacement (>= 0)
    float cumulativeStrikeSlipAbsM{};// m cumulative strike-slip displacement magnitude (>= 0)
    float dipRad{0.5235988f};        // rad Andersonian fault dip angle (30 deg thrust, 60 deg normal, 88 deg transform)
    float formationAgeYears{};       // yr planet age when fault nucleated
    int32_t sourceEdge{-1};          // originating IcoGrid edge index while pinned (-1 once advected off-edge)
    BoundaryClass boundary{BoundaryClass::None};
    bool active{false};
    bool operator==(const AdvectedFault& o) const noexcept {
        return id == o.id && vec3BitEqual(pA, o.pA) && vec3BitEqual(pB, o.pB)
            && vec3BitEqual(hangNormal, o.hangNormal) && cumulativeThrowM == o.cumulativeThrowM
            && cumulativeStrikeSlipM == o.cumulativeStrikeSlipM
            && cumulativeThrustM == o.cumulativeThrustM && cumulativeNormalM == o.cumulativeNormalM
            && cumulativeStrikeSlipAbsM == o.cumulativeStrikeSlipAbsM && dipRad == o.dipRad
            && formationAgeYears == o.formationAgeYears && sourceEdge == o.sourceEdge
            && boundary == o.boundary && active == o.active;
    }
};

// Primary lithology of a persistent stratigraphic unit.
enum class StratigraphicLithology : uint8_t {
    Limestone = 0,
    Mudstone,
    Sandstone,
    Conglomerate,
    Evaporite,
    VolcanicBasalt,
    VolcanicFelsic,
    Hornfels,
    Metamorphic,
};

// Grain-size and compositional provenance class matching hydrology::SedimentGrainClass (0..3)
// plus chemical and volcanic deposits (4..5) without introducing a tectonics -> hydrology cycle.
enum class StratigraphicGrainClass : uint8_t {
    FelsicCoarse = 0, // quartz/feldspar sand & gravel
    FelsicFine = 1,   // felsic silt & clay
    BasaltCoarse = 2, // mafic sand & gravel
    BasaltFine = 3,   // mafic silt & clay
    Chemical = 4,     // marine carbonate / evaporite
    Volcanic = 5,     // extrusive lava / tuff cap
};

// Compact, conserved, mergeable stratigraphic unit preserving depositional chronology,
// grain size, burial diagenesis / metamorphic P-T, bedding tilt, and hydrothermal/intrusive pulses.
struct StratigraphicUnit {
    uint32_t unitId{};                     // shared regional formation ID for cross-tile continuity
    StratigraphicLithology lithology{StratigraphicLithology::Mudstone};
    StratigraphicGrainClass grainClass{StratigraphicGrainClass::FelsicFine};
    float depositionAgeYears{};            // yr planet age when unit was deposited
    double thicknessM{};                   // m conserved solid-rock equivalent thickness (area*thicknessM exact)
    float provenanceFelsicShare{0.5f};     // 0..1 felsic vs mafic provenance share
    float porosity{0.35f};                 // 0..1 current compacted porosity (Athy 1930; Sclater & Christie 1980)
    float cementation{0.2f};               // 0..1 diagenetic cementation state
    float competence{};                    // 0..1 mechanical erosion resistance (0 -> derived from lithologyCompetence)
    float peakPressurePa{};                // Pa maximum lithostatic pressure reached by this unit
    float peakTempK{288.0f};               // K maximum temperature reached (burial + intrusive/hydrothermal pulses)
    float beddingDipRad{};                 // rad tectonic tilt of bedding plane [0, pi/2]
    geometry::Vec3 beddingStrike{};        // unit tangent strike vector of tilted bedding on S^2
    float hydrothermalAlteration{};        // 0..1 cumulative hydrothermal fluid alteration (#22, #23)
    float intrusivePulseTempK{};           // K peak magmatic contact-metamorphic pulse temperature (#20)
    float intrusivePulseAgeYears{};        // yr planet age of most recent intrusive/hydrothermal pulse
    bool operator==(const StratigraphicUnit& o) const noexcept {
        return unitId == o.unitId && lithology == o.lithology && grainClass == o.grainClass
            && depositionAgeYears == o.depositionAgeYears && thicknessM == o.thicknessM
            && provenanceFelsicShare == o.provenanceFelsicShare && porosity == o.porosity
            && cementation == o.cementation && competence == o.competence
            && peakPressurePa == o.peakPressurePa && peakTempK == o.peakTempK
            && beddingDipRad == o.beddingDipRad && vec3BitEqual(beddingStrike, o.beddingStrike)
            && hydrothermalAlteration == o.hydrothermalAlteration
            && intrusivePulseTempK == o.intrusivePulseTempK
            && intrusivePulseAgeYears == o.intrusivePulseAgeYears;
    }
};

} // namespace derivean::tectonics
