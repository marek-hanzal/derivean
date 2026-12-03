#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::water {

inline constexpr std::size_t WaveComponentCount = 6;
inline constexpr std::size_t MaxWaveImpulses = 8;
inline constexpr std::size_t MaxWaterVortices = 8;
inline constexpr int WaterFlowGridSize = 64;

enum class WaveImpulseKind : uint8_t {
    Splash = 0,     // Falling boulder, collapsed structure, heavy splash
    Landslide = 1,  // Coastal cliff slump or scree slide into sea/lake
    Earthquake = 2, // Submarine fault rupture or lake seismic seiche
    Volcano = 3,    // Subsea eruption, caldera collapse, or pyroclastic impact
    Impact = 4,     // Cosmic bolide / asteroid impact into ocean or lake
};

enum class WaterVortexKind : uint8_t {
    RiverEddy = 0,     // Coherent eddy shed at river bend, confluence, or estuarine shear front
    HeadlandWake = 1,  // Topographic Rossby / Karman wake eddy behind coastal cape or shoal
    Maelstrom = 2,     // High-circulation tidal-strait / opposing-current funnel maelstrom
};

// One directional linear gravity-wave carrier obeying finite-depth dispersion + wave-current Doppler.
struct WaveComponent {
    double dirX{1.0};
    double dirZ{0.0};
    double amplitude{0.0};   // m
    double wavelength{12.0}; // m
    double speed{4.3};       // m/s phase speed
    double phase{0.0};       // additive carrier phase in rad at the current ENU origin
    double intrinsicOmega{}; // rad/s in moving water (0 for unlabeled manual carriers)
};

// Radial dispersive wave packet emitted by discrete geophysical or gameplay events (splashes,
// landslides, earthquakes, volcanic eruptions). Propagates identically across oceans and lakes.
struct WaveImpulse {
    geometry::Vec3 origin{};            // local ENU metres (x, y, z)
    double startTime{};       // s (game wave clock)
    double amplitude{};       // m initial crest height at reference radius
    double wavelength{10.0};  // m carrier wavelength
    double speed{6.0};        // m/s group/phase propagation speed
    double damping{0.02};     // 1/m spatial attenuation
    WaveImpulseKind kind{WaveImpulseKind::Splash};
};

enum class WaterMedium : uint8_t { Any, Marine, Fresh };

// Explicit circular vortex with a prescribed core radius and depression.
struct WaterVortex {
    double x{};               // local ENU east m
    double z{};               // local ENU south m
    double coreRadius{6.0};   // m regularization radius r_c
    double circulation{};     // m^2/s signed circulation Gamma (+CW, -CCW viewed from above in +X=East/+Z=South ENU)
    double depression{};      // m maximum cyclostrophic core funnel drop (> 0)
    double suction{};         // m/s inward radial & downward entrainment speed at core edge
    WaterVortexKind kind{WaterVortexKind::RiverEddy};
    uint16_t waterBody{};     // local component that owns this vortex, 0 for standalone analytic inputs
};

// Non-local ocean/atmospheric forcing inputs for JONSWAP fetch-limited spectrum, swell, and wave-current interaction.
struct WaveForcing {
    double fetchMeters{180000.0}; // m upwind open-water distance F (Hasselmann et al. 1973 JONSWAP)
    double swellHeight{0.65};     // m significant height of an externally supplied incoming swell
    double swellPeriod{11.0};     // s dominant swell period Tp (8..16 s)
    double swellDirX{0.82};       // unit swell propagation direction east
    double swellDirZ{0.57};       // unit swell propagation direction south
    double currentX{0.0};         // m/s ambient ocean/tidal/river current east (Longuet-Higgins & Stewart 1961)
    double currentZ{0.0};         // m/s ambient ocean/tidal/river current south
    double localBedDepth{40.0};   // m local seabed depth for Fenton & McKee (1990) finite-depth dispersion
};

// Local biogeochemical & geological inputs governing real optical absorption and scatter of water.
struct WaterChemistry {
    double temperatureC{18.0};    // deg C at the water surface, modulates the chlorophyll proxy
    double salinity{35.0};        // kg/m^3 (fresh/brackish humic vs marine 35 g/L vs hypersaline)
    double sedimentTurbidity{0.0};// 0 (rock/clean sand) .. 1 (clay/silt/mud suspended fines)
    double carbonate{0.0};        // 0..1 limestone/chalk bright turquoise reflection
    double mineralIron{0.0};      // 0..1 optical contribution from supplied dissolved iron
    double marineBio{0.0};        // 0..1 resolved marine photosynthetic productivity
    double waterDepth{30.0};      // m local seabed depth (shallow shelf stirring vs deep pelagic)
};

struct WaterOptics {
    std::array<double, 3> absorption; // 1/m, RGB
    std::array<double, 3> scatter;    // RGB backscatter albedo
};

// Authoritative local 64x64 coastal bathymetry, Ekman/tidal/Manning flow, estuarine plume, and diagnostic curl.
struct WaterFlowGrid {
    int size{0};
    double cell{8.0};             // m per grid cell (64 * 8 = 512 m span)
    double originX{0.0};          // local ENU west edge (m)
    double originZ{0.0};          // local ENU north edge (m)
    std::vector<float> bedDepth;       // m below mean sea+tide, signed coastal depth for shading
    std::vector<float> waterDepth;     // m of actual marine or fresh water in this cell
    std::vector<WaterMedium> medium;   // Any denotes a cell without surface water
    std::vector<uint16_t> waterBody;   // 4-neighbor hydraulic components, 0 denotes a dry cell
    std::vector<uint8_t> openFaces;    // bit order west, east, north, south, all within the grid
    std::vector<float> slopeX;         // smooth uphill gradient dh/dx (pointing perpendicular into land)
    std::vector<float> slopeZ;         // smooth uphill gradient dh/dz
    std::vector<float> plumeTurbidity; // 0..1 estuarine freshwater/sediment mixing plume share
    std::vector<float> velX;           // m/s total surface water current east
    std::vector<float> velZ;           // m/s total surface water current south
    std::vector<float> vorticity;      // 1/s discrete curl zeta = dUz/dx - dUx/dz
    std::vector<float> rapids;         // 0..1 Froude-based river rapids
    std::vector<float> bankFoam;       // 0..1 resolved freshwater bank-impact aeration
    std::vector<float> windFetch;      // m effective upwind reach in inland water
    std::vector<float> iceCover;       // 0..1 seasonal freshwater lake/river ice lid (Stefan 1891; Ashton 1986)
    std::vector<WaterVortex> vortices; // explicit vortices supplied separately from the resolved current
};

// Point query of local shore bathymetry, currents, estuarine plume, and vortex swirl/depression.
struct WaterFlowSample {
    double bedDepth{40.0};
    double waterDepth{};
    WaterMedium medium{WaterMedium::Any};
    uint16_t waterBody{};
    double slopeX{0.0};
    double slopeZ{0.0};
    double plumeTurbidity{0.0};
    double velX{0.0};             // m/s total horizontal current (ambient + vortex swirl)
    double velZ{0.0};
    double downPull{0.0};         // m/s downward suction inside vortex funnel core
    double funnelDrop{0.0};       // m free-surface depression (> 0) from explicit vortex cores
    double vorticity{0.0};
    double rapids{0.0};
    double iceCover{0.0};
    bool valid{false};
};

struct WaterVortexSample {
    double funnelDrop{};
    double velX{};
    double velZ{};
    double slopeX{};
    double slopeZ{};
    double downPull{};
};

// Complete authoritative sea/lake wave, tide, current & vortex field at one instant around the player.
struct WaveField {
    double tideHeight{};          // m total ocean sea-level shift (astronomical tide + inverse barometer surge)
    double barometricSurge{};     // m inverse barometer sea-level rise from low atmospheric pressure (~1 cm/hPa)
    double rainIntensity{};       // 0..1 surface raindrop ripple drive from local liquid precipitation
    double springNeap{0.5};       // 0 (neap / quarter moon) .. 1 (spring / new or full moon)
    double windSpeed{};           // m/s local 10m wind speed
    double windDirX{1.0};         // unit wind direction east
    double windDirZ{0.0};         // unit wind direction south
    double fetchMeters{180000.0}; // m upwind open-water fetch F
    double dominantPeriod{8.0};   // s peak JONSWAP/swell wave period Tp
    double waveEnergy{};          // J/m^2 = rho * g * Hs^2 / 16
    double significantHeight{};   // m significant spectral wave height Hs before pointwise breaking/shoaling
    double time{};                // s continuous wave clock
    double seaLevel{};            // m mean sea level
    std::array<double, 3> absorption{0.36, 0.055, 0.018}; // 1/m Beer-Lambert spectral k(R,G,B) (Pope & Fry + chem)
    std::array<double, 3> scatter{0.0016, 0.014, 0.032};  // dark volume backscatter albedo (R,G,B)
    std::array<WaveComponent, WaveComponentCount> components{};
    std::vector<WaveImpulse> impulses;
    std::vector<WaterVortex> vortices;
    bool phasesInitialized{};
};

// Point evaluation of the authoritative wave surface at (x, z) over local water depth `bedDepth`.
struct WaveSample {
    double height{};     // m surface elevation relative to base water level (includes tide & vortex funnel)
    double normalX{};    // unit surface normal
    double normalY{1.0};
    double normalZ{};
    double vx{};         // m/s orbital/swash/vortex horizontal surface velocity east
    double vz{};         // m/s orbital/swash/vortex horizontal surface velocity south
    double steepness{};  // dimensionless local slope / crest sharpness
    double breaking{};   // 0..1 wave breaking intensity (shore shoaling + wind whitecap)
};

} // namespace derivean::water
