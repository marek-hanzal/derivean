#pragma once

#include "petrology/constant/Crust.hpp"
#include "tectonics/fn/SlabGeometry.hpp"
#include "tectonics/type/SlabPath.hpp"

namespace derivean::tectonics {

struct SlabDynamicsInput {
    double donorLidM{};
    double donorIntactTeM{};
    double donorExcessKgM2{};            // pre-eclogite column buoyancy anomaly (kg/m², >0 dense)
    double overridingTrenchwardMPerYr{}; // overriding-plate velocity toward trench in mantle frame (m/yr)
    double convergenceMPerYr{};          // trench-normal convergence rate (m/yr)
    double mantleViscRatio{1.0};         // mantleSolidViscosityRatio(ambientK)
};

struct SlabDynamics {
    double dipRad{petrology::SlabDefaultDipRad};  // dynamic upper-mantle slab dip (rad)
    double rollbackSpeedMPerYr{};                 // seaward trench-retreat velocity (m/yr, >= 0)
    double rollbackPropensity{};                  // 0..1 dimensionless rollback drive
    double arcOffsetM{petrology::SlabArcOffsetM}; // horizontal trench-to-arc offset H_arc / tan(dip) (m)
    double arcPathM{petrology::SlabArcPathM};     // down-dip trench-to-arc path length H_arc / sin(dip) (m)
};

struct SlabPathAdvance {
    SlabPathMaterial delivered;
    double deliveredExcessKg{};
    double dissolvedCarbonateMol{};    // carbonate dissolved by slab pore fluid at arc depth (Lan et al. 2023)
    double arcTopPressurePa{};         // felsic-sediment-weighted slab top pressure at arc exit
    double arcTopKelvin{};             // felsic-sediment-weighted slab top temperature at arc exit
    double deliveredThermalDeficitJ{}; // J thermal enthalpy deficit carried into deep slab stock
};

struct SlabPathReturn {
    SlabPathMaterial material;
    double areaM2{};
    double lidVolumeM3{};
    double remainingWaterM3{};
};

// Dynamic slab dip, trench-retreat velocity, and dip-dependent arc geometry from slab
// negative buoyancy, flexural bending resistance, upper-plate motion in the mantle reference
// frame, and Stokes mantle return-flow drag (Lallemand, Heuret & Boutelier 2005; Heuret &
// Lallemand 2005; Schellart et al. 2007, 2008; Funiciello et al. 2008; Syracuse & Abers 2006).
SlabDynamics computeSlabDynamics(const SlabDynamicsInput& input);

// Seaward trench-suction traction per trench metre (N/m) exerted on the overriding margin
// during slab rollback (Conrad & Lithgow-Bertelloni 2004; Schellart et al. 2007; Lallemand et al. 2005).
double slabTrenchSuctionNPerM(double netSlabPullNPerM, double dipRad, double rollbackPropensity);

SlabPathMaterial slabPathInventory(const SlabPath& path);

// Material enters at the trench and travels only with accepted underthrusting.
// Only the portion that passes the represented arc depth enters deep transit.
SlabPathAdvance advanceSlabPath(SlabPath& path, double acceptedDistanceM, SlabPathIntake intake,
                                double dtYears, double ambientKelvin);

// Fast-path for stalled shallow slabs (zero accepted distance, zero incoming material):
// conducts heat, updates signedAttachedKg, and returns remaining path water in a single pass.
double advanceSlabPathStalled(SlabPath& path, double dtYears, double ambientKelvin);

// Buoyant exhumation back up the dipping interface when net buoyancy exceeds
// trench compression plus attached deep pull, conserving rock, water, carbon, and lid.
SlabPathReturn retreatSlabPath(SlabPath& path, double distanceM, double trenchLengthM,
                               double dtYears, double ambientKelvin);

} // namespace derivean::tectonics
