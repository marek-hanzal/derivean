#pragma once

#include "geometry/fn/TangentAnchor.hpp"
#include "geomorphology/type/CascadeTile.hpp"
#include "geomorphology/type/RollingHistory.hpp"
#include "planet/type/World.hpp"
#include "planet/type/WorldSample.hpp"
#include "planet/type/WorldSnapshot.hpp"
#include "terrain/type/TerrainColumn.hpp"
#include "tsunami/type/Tsunami.hpp"
#include "water/fn/WaterFlow.hpp"
#include "weather/type/SpectralAir.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::terrain { struct TerrainBreakdown; }

namespace derivean::planet {

// Evolves the planet on the standard production grid profile, initialises the spectral atmosphere
// and steps it to warm spin-up.
World makeStandardWorld(uint64_t seed, double ageYears, int spectralT = 42,
                        core::Workers* workers = nullptr);

// Evolves the planet on an explicit PlanetaryGridSpec, initialises the spectral atmosphere
// and steps it to warm spin-up.
World makeWorld(uint64_t seed, double ageYears, grid::PlanetaryGridSpec gridSpec, int spectralT = 42,
                core::Workers* workers = nullptr);

// Starts the same atmosphere and gameplay over pre-evolved geology.
World makeWorld(Planet geology, double ageYears, int spectralT, core::Workers* workers = nullptr);

// Advances one atmospheric weather interval (volcanic ash/forcing, window-integrated impact ejecta
// dust, and T42 SpectralAir dynamics/moisture). Shared across boot spin-up, sync advance, and worker jobs.
void stepWorldWeather(weather::SpectralAir& air, const Planet& planet,
                      const std::vector<seismology::GeoSite>& geoSites,
                      const astronomy::Instant& instant, double dtSeconds,
                      core::Workers* workers = nullptr,
                      const volcanism::VolcanicFlowState* flowState = nullptr);

// Reports whether a geological commit occurs at or before `calendarSeconds` (used by async weather dispatch
// so background workers never step across a geological commit boundary).
bool geologyCommitDueBefore(World& world, double calendarSeconds);

// Returns the calendar second of the next geological commit at or before `horizonSeconds`,
// or +infinity if no commit occurs by `horizonSeconds` (or if live geology is halted).
double nextGeologyCommitSeconds(World& world, double horizonSeconds);

// Returns the earliest calendar second at which the next geological commit (including dt/2
// retry halving) could occur at or before `horizonSeconds`, or +infinity if none is reachable.
double safeAsyncWeatherHorizonSeconds(World& world, double horizonSeconds);

// Returns the calendar second of a currently pending staged geological commit,
// or +infinity when no staged commit is pending.
double stagedGeologyCommitSeconds(const World& world) noexcept;

// Clears a latched permanent live-geology halt (e.g. after external reset, seek, or recovery).
void resetGeologyHalt(World& world) noexcept;

// Advances the astronomical clock, continuous planetary physics and spectral atmosphere toward `calendarSeconds`.
// Splits calendar advances cleanly at every geological commit boundary so every pre-commit weather interval
// evaluates on the pre-commit surface regardless of step size or `maxAirSteps` budget.
// Returns true if a geological surface step updated planet elevation / sea level.
bool advanceWorld(World& world, double calendarSeconds, int maxAirSteps = 8,
                  core::Workers* workers = nullptr);

// Picks a habitable coastal/land spawn direction on S^2 for a given seed.
geometry::Vec3 findSpawn(const World& world, core::Workers* workers = nullptr);

// Pure 3D ECEF query: answers geology, material (incl. ocean Water), wind, temperature, pressure,
// humidity, precipitation, dust/chemistry, gravity and Sun/Moon at any 3D point `ecefPos` (m from centre).
WorldSample sampleWorld(const World& world, geometry::Vec3 ecefPos, int32_t* cellHint = nullptr,
                        const terrain::TerrainColumn* precomputedCol = nullptr);
WorldSample sampleWorld(const World& world, geometry::Vec3 ecefPos, QueryHint& hint,
                        const terrain::TerrainColumn* precomputedCol = nullptr);

// Fast surface-only query at unit direction `unitDir` (returns groundHeight, rockHeight, surface material, etc.).
WorldSample sampleSurface(const World& world, geometry::Vec3 unitDir, int32_t* cellHint = nullptr);
WorldSample sampleSurface(const World& world, geometry::Vec3 unitDir, QueryHint& hint);

// Encapsulated terrain, climate, sea-ice, volcanic-air, and tsunami queries for external modules
// (`@engine`, `@app`, `@render`) without exposing `IcoGrid`, `locateTriangle`, or internal Planet fields.
terrain::TerrainColumn samplePlanetTerrain(const Planet& planet, geometry::Vec3 unitDir,
                                           QueryHint* hint = nullptr, double filterMeters = 0.0,
                                           const geomorphology::CascadeSampleProvider* cascade = nullptr,
                                           terrain::TerrainBreakdown* breakdown = nullptr);
terrain::TerrainColumn samplePlanetTerrain(const World& world, geometry::Vec3 unitDir,
                                           QueryHint* hint = nullptr, double filterMeters = 0.0,
                                           terrain::TerrainBreakdown* breakdown = nullptr);
// Root cubed-sphere cascade parent sampler exporting authoritative natural topography, explicit
// water identity, ordered stratigraphy, and structural/tectonic forcing from immutable Planet.
geomorphology::CascadeSurfaceSample samplePlanetCascade(const Planet& planet, geometry::Vec3 unitDir) noexcept;
const geomorphology::RollingHistoryWindow* planetRollingHistory(const Planet& planet) noexcept;
double sampleWorldMeanTemperatureK(const World& world, geometry::Vec3 unitDir, QueryHint* hint = nullptr);
PlanetMacroClimate samplePlanetMacroClimate(const Planet& planet, geometry::Vec3 unitDir, QueryHint* hint = nullptr);
double samplePlanetMarineSeaIce(const Planet& planet, geometry::Vec3 unitDir, double seaLevel, QueryHint* hint = nullptr);
tsunami::TsunamiSample sampleWorldTsunami(const World& world, geometry::Vec3 unitDir,
                                          double bedDepthM, double calendarSeconds);
std::vector<tsunami::TsunamiSignal> worldTsunamiSignals(const World& world, geometry::Vec3 unitDir,
                                                        double calendarSeconds, double horizonM);
weather::AirSample sampleWorldVolcanicAir(const World& world, geometry::Vec3 unitDir,
                                          double altitudeAboveRadiusM, double calendarSeconds);
const volcanism::VolcanicDepositSnapshot* activeVolcanicDeposits(const World& world) noexcept;
volcanism::VolcanicFlowUpdate advanceWorldVolcanicFlows(World& world, double targetSeconds,
                                                        int maxQuanta = 128,
                                                        bool deferSnapshotRefresh = false);
void flushWorldVolcanicMaterialSnapshot(World& world);
water::WaveForcing computePlanetWaveForcing(
    const Planet& planet, const geometry::TangentAnchor& anchor,
    double eyeX, double eyeZ, double windX, double windZ,
    double seaLevel, double tideHeight,
    double localCurrentX = 0.0, double localCurrentZ = 0.0, double localBedDepth = 40.0);
water::WaterFlowGrid buildPlanetWaterFlowGrid(
    const Planet& planet, geometry::Vec3 moonDir, const geometry::TangentAnchor& anchor,
    double centerX, double centerZ, double seaLevel, double tideHeight, double springNeap,
    double windX, double windZ, double calendarSeconds,
    water::WaterFlowTerrain* terrain = nullptr, core::Workers* pool = nullptr,
    double refAirTempC = 15.0, double refElevM = 0.0);

// Batched terrain voxel block sampler in a local orthonormal tangent frame (X=east, Y=up, Z=south).
// Thread-safe: reads only immutable `planet`. Returns Air above ground (ocean is represented via `seaLevel`).
void sampleBlock(const Planet& planet, const geometry::TangentAnchor& anchor,
                 double originX, double originY, double originZ, double step,
                 int countX, int countY, int countZ, material::Material* out,
                 const geomorphology::CascadeSampleProvider* cascade = nullptr);
void sampleBlock(const World& world, const geometry::TangentAnchor& anchor,
                 double originX, double originY, double originZ, double step,
                 int countX, int countY, int countZ, material::Material* out);

} // namespace derivean::planet
