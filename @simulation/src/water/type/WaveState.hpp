#pragma once

#include "geometry/type/Vec3.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::sim {

inline constexpr std::size_t WaveComponentCount = 6;
inline constexpr std::size_t MaxWaveImpulses = 8;

enum class WaveImpulseKind : uint8_t {
    Splash = 0,     // Falling boulder, collapsed structure, heavy splash
    Landslide = 1,  // Coastal cliff slump or scree slide into sea/lake
    Earthquake = 2, // Submarine fault rupture or lake seismic seiche
    Volcano = 3,    // Subsea eruption, caldera collapse, or pyroclastic impact
};

// One coherent directional Gerstner gravity-wave train obeying c = sqrt(g * lambda / (2 * pi)).
struct WaveComponent {
    double dirX{1.0};
    double dirZ{0.0};
    double amplitude{0.0};   // m
    double wavelength{12.0}; // m
    double speed{4.3};       // m/s phase speed
    double steepness{0.35};  // Gerstner Q in [0..1]
    double phase{0.0};       // rad
};

// Radial dispersive wave packet emitted by discrete geophysical or gameplay events (splashes,
// landslides, earthquakes, volcanic eruptions). Propagates identically across oceans and lakes.
struct WaveImpulse {
    Vec3 origin{};            // local ENU metres (x, y, z)
    double startTime{};       // s (game wave clock)
    double amplitude{};       // m initial crest height at reference radius
    double wavelength{10.0};  // m carrier wavelength
    double speed{6.0};        // m/s group/phase propagation speed
    double damping{0.02};     // 1/m spatial attenuation
    WaveImpulseKind kind{WaveImpulseKind::Splash};
};

// Local biogeochemical & geological inputs governing real optical absorption and scatter of water.
struct WaterChemistry {
    double temperatureC{18.0};    // deg C (tropical oligotrophic clear vs cold chlorophyll-rich)
    double salinity{35.0};        // kg/m^3 (fresh/brackish humic vs marine 35 g/L vs hypersaline)
    double sedimentTurbidity{0.0};// 0 (rock/clean sand) .. 1 (clay/silt/mud suspended fines)
    double carbonate{0.0};        // 0..1 limestone/chalk bright turquoise reflection
    double mineralIron{0.0};      // 0..1 volcanic/hydrothermal/Archean dissolved Fe/silica
    double planetAgeGyr{4.6};     // Gyr (< 2.2 Gyr anoxic Archean Fe2+ green seas)
    double waterDepth{30.0};      // m local seabed depth (shallow shelf stirring vs deep pelagic)
};

// Complete authoritative sea/lake wave & astronomical tide field at one instant around the player.
struct WaveField {
    double tideHeight{};          // m total ocean sea-level shift (astronomical tide + inverse barometer surge)
    double barometricSurge{};     // m inverse barometer sea-level rise from low atmospheric pressure (~1 cm/hPa)
    double rainIntensity{};       // 0..1 surface raindrop ripple drive from local liquid precipitation
    double springNeap{0.5};       // 0 (neap / quarter moon) .. 1 (spring / new or full moon)
    double windSpeed{};           // m/s local 10m wind speed
    double windDirX{1.0};         // unit wind direction east
    double windDirZ{0.0};         // unit wind direction south
    double waveEnergy{};          // J/m^2 = (1/8) * rho * g * Hs^2
    double significantHeight{};   // m significant wave height Hs
    double time{};                // s continuous wave clock
    double seaLevel{};            // m mean sea level
    std::array<double, 3> absorption{0.36, 0.055, 0.018}; // 1/m Beer-Lambert spectral k(R,G,B) (Pope & Fry + chem)
    std::array<double, 3> scatter{0.0016, 0.014, 0.032};  // dark volume backscatter albedo (R,G,B)
    std::array<WaveComponent, WaveComponentCount> components{};
    std::vector<WaveImpulse> impulses;
};

// Point evaluation of the authoritative wave surface at (x, z) over local water depth `bedDepth`.
struct WaveSample {
    double height{};     // m surface elevation relative to base water level (includes tide for oceans)
    double dispX{};      // m Gerstner horizontal crest displacement east
    double dispZ{};      // m Gerstner horizontal crest displacement south
    double normalX{};    // unit surface normal
    double normalY{1.0};
    double normalZ{};
    double vx{};         // m/s orbital/swash horizontal surface velocity east
    double vz{};         // m/s orbital/swash horizontal surface velocity south
    double steepness{};  // dimensionless local slope / crest sharpness
    double breaking{};   // 0..1 wave breaking intensity (shore shoaling + wind whitecap)
};

} // namespace derivean::sim
