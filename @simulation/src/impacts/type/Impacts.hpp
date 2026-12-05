#pragma once
#include "geometry/type/Vec3.hpp"
#include <cstdint>

namespace derivean::impacts {

enum class ImpactorKind : uint8_t {
    Stony = 0, // Chondritic / silicate asteroid (~3000 kg/m^3, strength ~3 MPa)
    Iron = 1,  // Metallic iron-nickel core fragment (~7800 kg/m^3, strength ~100 MPa)
    Comet = 2, // Porous icy comet nucleus (~1000 kg/m^3, strength ~0.15 MPa)
};
// Holsapple (1993), Melosh (1989), Chyba et al. (1993), Collins et al. (2005),
// Schultz & Gault (1990), Pierazzo & Melosh (2000), and Poncelet (1839) / Allen et al. (1957) impact outcome.
struct CraterScaling {
    double impactorMassKg{};     // Pre-entry impactor mass m = (pi/6) * rho_i * L^3 (kg)
    double angleDeg{45.0};       // Entry angle from local horizontal (deg, 5..90)
    double energyJoules{};       // Pre-entry kinetic energy (J)
    double tntKilotons{};        // Equivalent yield (1 kt TNT = 4.184e12 J)
    double surfaceVelocityMs{};  // Remaining velocity at ground/ocean impact (0 on airburst)
    double rockVelocityMs{};     // Velocity at rock contact after any water drag
    double waterCavityM{};       // Transient cavity diameter in standing water (m)
    double waterEnergyJoules{};  // Kinetic energy deposited above the bed
    double airburstAltM{};       // Breakup/burst altitude (m above surface; 0 on ground strike)
    bool airburst{};             // True if atmospheric pancake disruption prevents ground cratering
    double transientDiameterM{}; // Gravity-regime transient cavity diameter D_tc (m)
    double finalDiameterM{};     // Final rim-to-rim equivalent crater diameter D_fr (m)
    double depthM{};             // Final rim-to-floor depth d_fr (m)
    double rimHeightM{};         // Raised structural rim + ejecta height above pre-impact surface (m)
    double centralPeakM{};       // Central rebound peak height above floor (m; > 0 for complex craters)
    double peakRingM{};          // Inner peak-ring height above floor (m; > 0 for multi-ring basins)
    double ejectaRadiusM{};      // Continuous ejecta blanket outer reach (m)
    double meltThicknessM{};     // Impact melt sheet thickness on crater floor (m)
    double ellipticity{1.0};     // Downrange/crossrange axis ratio a/b (>= 1.0; > 1.0 for oblique theta < 15 deg)
    double penetrationDepthM{};  // Poncelet (1839) / hydrodynamic projectile penetration stopping depth (m)
    double gougeLengthM{};       // Oblique uprange entry trench / gouge length along flight direction (m)
    double survivingMassKg{};    // Unvaporized projectile mass arrested in crater/trench (Pierazzo & Melosh 2000, kg)
    double ejectaDustKg{};       // Fine sub-10 um ejecta/condensate aerosol injected into air (Toon et al. 1997, kg)
    double fireballRadiusM{};    // Thermal fireball radius R_f = 0.002 * E^(1/3) (Collins et al. 2005, m)
    double peakThermalJ{};       // Radiated thermal energy eta * E from fireball (Collins et al. 2005, J)
};

// Incoming body in the initial bombardment boundary condition.
struct PrimordialImpactor {
    uint64_t id{};
    double arrivalYears{};
    geometry::Vec3 direction;
    geometry::Vec3 downrange;
    double diameterM{};
    double velocityKmS{};
    double angleDeg{};
    ImpactorKind kind{};
};

// Preserved planetary impact crater or multi-ring basin formed during deep-time evolution.
struct ImpactCrater {
    uint64_t id{};
    geometry::Vec3 unitDir;          // Current ECEF position, advected by solid crust
    geometry::Vec3 impactDirTangent; // Current ECEF unit tangent vector pointing downrange
    ImpactorKind kind{ImpactorKind::Stony};
    double formedAtYears{};     // Planetary age at impact (yr)
    double impactAngleDeg{45.0}; // Entry angle from local horizontal (deg, Shoemaker 1962)
    double ellipticity{1.0};    // Downrange/crossrange axis ratio a/b (Elbeshausen et al. 2013)
    double radiusM{};           // Final equivalent rim-to-rim radius R = D_fr / 2 (m)
    double depthM{};            // Un-eroded rim-to-floor depth (m)
    double rimHeightM{};        // Un-eroded raised rim height above pre-impact surface (m)
    double centralPeakM{};      // Un-eroded central rebound peak height (m)
    double peakRingM{};         // Un-eroded inner peak-ring height (m)
    double ejectaRadiusM{};     // Outer reach of continuous ejecta blanket (m)
    double meltThicknessM{};    // Impact melt sheet thickness on floor for conductive cooling (m)
    double survivingMassKg{};   // Arrested unvaporized meteorite mass at downrange floor (kg)
    double cosReach{1.0};       // cos(maxReach / PlanetRadius) for O(1) dot-product rejection
    double energyJoules{};
    double freshness{1.0};      // 0..1 preservation state after viscous relaxation & fluvial erosion
    bool excavationAttempted{}; // a coarse footprint is considered only when the impact arrives
    bool excavatedOnGrid{};     // True once conservatively excavated into planet::Planet crustal reservoirs
    bool operator==(const ImpactCrater&) const = default;
};

// High-resolution analytic crater relief, shock-lithology, and cooling thermal anomaly at a point on S^2.
struct ImpactRelief {
    double offset{};        // m continuous surface height delta
    geometry::Vec3 grad;    // m/m exact tangent-plane gradient
    double meltSheet{};     // 0..1 impact melt / shock-metamorphosed floor intensity
    double ejecta{};        // 0..1 fresh impact-breccia ejecta blanket intensity
    double residualHeatK{}; // K surface temperature anomaly from cooling melt sheet (Carslaw & Jaeger 1959)
    double meteoriteCore{}; // 0..1 arrested unvaporized meteorite/core exposure at downrange cavity floor
    ImpactorKind meteoriteCoreKind{ImpactorKind::Stony}; // composition of the crater owning `meteoriteCore`
    const ImpactCrater* dominant{nullptr};
};

// Conservative active footprint radius and vertical relief extrema for a single crater (at mip = 1).
struct CraterReliefBounds {
    double activeRadiusM{}; // Max great-circle distance where fine relief != 0 (m)
    double maxPositiveM{};  // Rigorous upper bound on max(0, h(u)) across active footprint (m)
    double maxNegativeM{};  // Rigorous upper bound on max(0, -h(u)) across active footprint (m)
};

// Deterministic live calendar-time atmospheric bolide, airburst, or ground/ocean impactor.
struct ImpactEvent {
    uint64_t id{};
    geometry::Vec3 unitDir;     // Nadir / ground strike unit direction on S^2 (ECEF)
    geometry::Vec3 entryDir;    // Unit vector pointing back along incoming radiant trajectory (ECEF)
    double startSeconds{};      // World calendar time of peak airburst / ground strike (s)
    double durationSec{};       // Active tracking window (s)
    ImpactorKind kind{ImpactorKind::Stony};
    double diameterM{};
    double velocityKmS{};
    double angleDeg{45.0};
    double rockVelocityMs{};
    double impactorMassKg{};
    double energyJoules{};
    double tntKilotons{};
    double surfaceAltitudeM{};  // m above PlanetRadius at the air-to-ground or water interface
    double airburstAltM{};      // m above that interface (> 0 for airburst)
    double craterDiameterM{};   // m (0 for airburst, Holsapple 1993 final diameter for surface impact)
    double ellipticity{1.0};    // Downrange/crossrange ratio a/b for oblique surface strike
    double penetrationDepthM{}; // Projectile stopping depth in ground (m)
    double gougeLengthM{};      // Oblique entry trench / gouge length (m)
    double survivingMassKg{};   // Unvaporized meteorite mass arrested at ground strike (kg)
    double ejectaDustKg{};      // Fine wind-transported ejecta/aerosol mass released (kg)
    double fireballRadiusM{};   // Thermal fireball radius (m)
    double peakThermalJ{};      // Radiated thermal energy (J)
    double waterCavityM{};      // Transient cavity diameter in standing water (m)
    double waterEnergyJoules{}; // Kinetic energy deposited above the bed
    bool overOcean{};
};

// Local observer optical flash, fireball thermal pulse, wind-borne dust plume, and delayed acoustic shockwave.
struct ImpactLocalEffect {
    double flashIntensity{};      // 0..1 peak optical flash across sky & terrain
    geometry::Vec3 flashDirEcef;  // Unit direction from observer toward flash in ECEF
    double blastOverpressurePa{}; // Collins et al. (2005) / Glasstone-Dolan (1977) blast overpressure (Pa)
    double boomPeakPa{};          // Peak shockwave overpressure (Pa) for ramp-independent boom loudness
    double shakeIntensity{};      // 0..1 local shockwave shake amplitude
    double thermalFluxWm2{};      // Instantaneous fireball thermal irradiance at observer (W/m^2)
    double thermalFluenceJm2{};   // Total incident thermal pulse fluence at observer (J/m^2)
    double thermalTempRiseK{};    // Local air/ground heating from fireball pulse & cooling crater floor (K)
    double dustPlumeKgM3{};       // Downwind advected impact ejecta dust plume concentration (kg/m^3)
    double nearestKm{1e9};
    double nearestKt{};
    uint64_t boomEventId{};       // Non-zero while acoustic blast wave passes the observer
};
// Site-level impact crater and live bolide telemetry for Field Inspector & queries.
struct ImpactSummary {
    int preservedCraters{};
    int activeBolides{};
    double nearestCraterKm{1e9};
    double nearestCraterDiamKm{};
    double nearestCraterAgeMyr{};
    double nearestCraterFreshness{};
    double nearestCraterAngleDeg{45.0};
    double nearestCraterEllipticity{1.0};
    bool insideCrater{};
};

} // namespace derivean::impacts
