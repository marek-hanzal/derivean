#pragma once

#include "astronomy/type/Instant.hpp"
#include "astronomy/type/Sky.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/type/Vec3.hpp"
#include "material/constant/Materials.hpp"
#include "seismology/type/GeoEvents.hpp"
#include "impacts/type/Impacts.hpp"
#include "weather/type/SpectralAir.hpp"
#include "planet/type/Planet.hpp"
#include "ocean/type/Tsunami.hpp"
#include "volcanism/type/VolcanicFlow.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <cstdint>
#include <vector>

namespace derivean::sim {

// Unified sphere-first world state: icosahedral dual Voronoi planet + pure spectral Y_lm atmosphere
// + S2 astronomical Earth-Sun-Moon geometry + live seismic/volcanic geodynamics. No flat planet, no cubed-sphere seams.
struct SphereWorld {
    planet::Planet planet;
    weather::SpectralAir air;
    astronomy::Instant instant;
    astronomy::Sky sky;
    std::vector<seismology::GeoSite> geoSites;
    std::vector<seismology::GeoEvent> activeEvents;
    std::vector<impacts::ImpactEvent> activeImpacts;
    std::vector<seismology::GeoEvent> visibleEruptions; // active columns and their short post-cutoff tails
    volcanism::VolcanicFlowState volcanicFlows;
    ocean::TsunamiState tsunamis;
};

// Complete physical answer at any 3D point in planet-centred Earth-fixed space (ECEF, metres).
struct SphereSample {
    geometry::Vec3 unitDir;            // unit radial direction on S²
    double altitude{};       // m above PlanetRadius
    double latitude{};       // rad [-π/2, π/2]
    double longitude{};      // rad [-π, π]

    // Ground & Geology
    double groundHeight{};   // m above PlanetRadius
    double rockHeight{};     // m above PlanetRadius
    double seaLevel{};       // m above PlanetRadius
    double freshwaterLevel{ocean::DryWaterLevel}; // m above PlanetRadius (> groundHeight in lakes; DREV-014)
    double riverLevel{ocean::DryWaterLevel};      // m above PlanetRadius (> groundHeight in running channels)
    geometry::Vec3 riverVelocity{};                  // m/s tangent channel velocity in ECEF
    double riverDischarge{}; // m³/yr persisted fluvial discharge (DREV-014)
    double waterDepth{};     // m (> 0 under ocean or freshwater)
    double geotherm{};       // K/m
    double digFloor{};       // m below groundHeight (physical brittle-ductile limit)
    material::Material surface{material::Material::Bedrock};
    material::Material material{material::Material::Air};
    petrology::Basement basement{petrology::Basement::Oceanic};
    geometry::Vec3 plateVelocity;      // m/yr emergent viscoplastic plate motion (ECEF)
    double divergence{};     // 1/yr (>0 ridge/rift, <0 subduction/orogeny)
    double mantleTemp{};     // K mantle thermal anomaly beneath this column
    double magmaShare{};     // 0..1 surface molten fraction (1.0 in Hadean magma ocean)
    double primordialSilicaMassFraction{}; // liquid/quenched SiO₂ of the primordial surface
    volcanism::VolcanicDepositSample volcanicDeposit;
    double dayHours{24.0};   // h current planetary rotation period

    // Atmosphere, Weather & Chemistry (directly in ECEF ℝ³)
    geometry::Vec3 wind;               // m/s tangent vector in ECEF
    double temperature{};    // K
    double pressure{};       // Pa (local station pressure at altitude)
    double seaLevelPressure{101325.0}; // Pa (MSL synoptic pressure, DREV-020)
    double humidity{};       // 0..1
    double precipitation{};  // m/s
    double snowShare{};      // 0..1
    double cloudCover{};     // 0..1
    double dust{};           // kg/m³
    double volcanicAshOpticalDepth{};
    double snowpack{};       // kg/m² authoritative SWE (DREV-014)
    double soilMoisture{};   // kg/m² authoritative soil moisture (DREV-014)
    double surfaceWater{};   // kg/m² authoritative land surface water (DREV-014)
    double salinity{};       // kg/m³
    geometry::Vec3 oceanCurrent;       // m/s surface ocean current in ECEF (zero on dry land)
    double seaSurfaceTemp{}; // K coupled sea surface temperature
    double oceanUpwelling{}; // m/s Ekman upwelling velocity
    double seaIce{};         // 0..1 polar sea-ice concentration (zero on dry land or warm ocean)
    double freshwaterIce{};  // 0..1 seasonal freshwater lake/river ice cover (Stefan 1891; Ashton 1986)
    double freshwaterIceThicknessM{}; // m seasonal freshwater lake/river ice thickness
    seismology::GeoEventSummary geoEvents; // live global seismic & volcanic activity relative to this site
    impacts::ImpactSummary impacts;     // preserved planetary impact craters & active bolides relative to this site

    // Space & Gravity
    geometry::Vec3 gravity;            // m/s² radial toward centre
    geometry::Vec3 sunDir;             // unit vector toward Sun (ECEF)
    geometry::Vec3 moonDir;            // unit vector toward Moon (ECEF)
    double solarIrradiance{};// W/m²
};

// Ready-to-render 3D icosahedral sphere mesh of the whole planet (for orbital/horizon view).
struct GlobeMeshData {
    std::vector<float> positions;    // 3 * N floats, ECEF unit positions on S²
    std::vector<float> normals;      // 3 * N floats, smooth area-weighted surface normals (eliminates flat facets)
    std::vector<float> elevations;   // N floats, m above PlanetRadius
    std::vector<float> waterLevel;   // N floats, standing water head in m above PlanetRadius, or DryWaterLevel
    std::vector<float> crust;        // N floats, continental felsic thickness (m) for submerged shelf/craton overlay
    std::vector<float> meltShare;    // 0..1 exposed melt coverage at globe resolution
    std::vector<float> tectonics;    // 3 * N floats: compression, extension, dominant shear (% / Myr)
    std::vector<float> diagnostics;  // 4 * N floats: [slope m/m, TPI relief metres (<0 canyon/hole, >0 ridge), temp C, precip m/yr]
    std::vector<float> oceanFlow;    // 4 * N floats: [currentEast m/s, currentNorth m/s, seaIce 0..1, upwelling m/day]
    std::vector<float> colors;       // 3 * N sRGB floats from the sampled material
    std::vector<uint32_t> indices;   // 3 * T triangle indices
    double radius{geometry::PlanetRadius};
    double seaLevel{};
    double surfaceKelvin{};
};

} // namespace derivean::sim
