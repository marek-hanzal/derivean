#pragma once

#include "geometry/type/Vec3.hpp"
#include "impacts/type/Impacts.hpp"
#include "material/type/MaterialDefinition.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/type/Basement.hpp"
#include "seismology/type/GeoEvents.hpp"
#include "volcanism/type/VolcanicFlow.hpp"

namespace derivean::planet {

// Complete physical answer at any 3D point in planet-centred Earth-fixed space (ECEF, metres).
struct WorldSample {
    geometry::Vec3 unitDir;            // unit radial direction on S^2
    double altitude{};                 // m above PlanetRadius
    double latitude{};                 // rad [-pi/2, pi/2]
    double longitude{};                // rad [-pi, pi]

    // Ground & Geology
    double groundHeight{};             // m above PlanetRadius
    double rockHeight{};               // m above PlanetRadius
    double seaLevel{};                 // m above PlanetRadius
    double freshwaterLevel{ocean::DryWaterLevel}; // m above PlanetRadius (> groundHeight in lakes; DREV-014)
    double riverLevel{ocean::DryWaterLevel};      // m above PlanetRadius (> groundHeight in running channels)
    geometry::Vec3 riverVelocity{};               // m/s tangent channel velocity in ECEF
    double riverDischarge{};           // m^3/yr persisted fluvial discharge (DREV-014)
    double waterDepth{};               // m (> 0 under ocean or freshwater)
    double geotherm{};                 // K/m
    double digFloor{};                 // m below groundHeight (physical brittle-ductile limit)
    material::Material surface{material::Material::Bedrock};
    material::Material material{material::Material::Air};
    petrology::Basement basement{petrology::Basement::Oceanic};
    geometry::Vec3 plateVelocity;      // m/yr emergent viscoplastic plate motion (ECEF)
    double divergence{};               // 1/yr (>0 ridge/rift, <0 subduction/orogeny)
    double mantleTemp{};               // K mantle thermal anomaly beneath this column
    double magmaShare{};               // 0..1 surface molten fraction (1.0 in Hadean magma ocean)
    double primordialSilicaMassFraction{}; // liquid/quenched SiO2 of the primordial surface
    volcanism::VolcanicDepositSample volcanicDeposit;
    double dayHours{24.0};             // h current planetary rotation period

    // Atmosphere, Weather & Chemistry (directly in ECEF R^3)
    geometry::Vec3 wind;               // m/s tangent vector in ECEF
    double temperature{};              // K
    double pressure{};                 // Pa (local station pressure at altitude)
    double seaLevelPressure{101325.0}; // Pa (MSL synoptic pressure, DREV-020)
    double humidity{};                 // 0..1
    double precipitation{};            // m/s
    double snowShare{};                // 0..1
    double cloudCover{};               // 0..1
    double dust{};                     // kg/m^3
    double volcanicAshOpticalDepth{};
    double snowpack{};                 // kg/m^2 authoritative SWE (DREV-014)
    double soilMoisture{};             // kg/m^2 authoritative soil moisture (DREV-014)
    double surfaceWater{};             // kg/m^2 authoritative land surface water (DREV-014)
    double salinity{};                 // kg/m^3
    geometry::Vec3 oceanCurrent;       // m/s surface ocean current in ECEF (zero on dry land)
    double seaSurfaceTemp{};           // K coupled sea surface temperature
    double oceanUpwelling{};           // m/s Ekman upwelling velocity
    double seaIce{};                   // 0..1 polar sea-ice concentration (zero on dry land or warm ocean)
    double freshwaterIce{};            // 0..1 seasonal freshwater lake/river ice cover (Stefan 1891; Ashton 1986)
    double freshwaterIceThicknessM{};  // m seasonal freshwater lake/river ice thickness
    seismology::GeoEventSummary geoEvents; // live global seismic & volcanic activity relative to this site
    impacts::ImpactSummary impacts;        // preserved planetary impact craters & active bolides relative to this site

    // Space & Gravity
    geometry::Vec3 gravity;            // m/s^2 radial toward centre
    geometry::Vec3 sunDir;             // unit vector toward Sun (ECEF)
    geometry::Vec3 moonDir;            // unit vector toward Moon (ECEF)
    double solarIrradiance{};          // W/m^2
};

} // namespace derivean::planet
