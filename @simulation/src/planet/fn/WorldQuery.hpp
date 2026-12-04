#pragma once

#include "geometry/fn/TangentAnchor.hpp"
#include "planet/type/World.hpp"
#include "planet/type/WorldSample.hpp"
#include "terrain/type/TerrainColumn.hpp"

#include <cstdint>

namespace derivean::core { class Workers; }

namespace derivean::planet {

// Evolves the planet, initialises the spectral atmosphere and steps it to warm spin-up.
World makeWorld(uint64_t seed, double ageYears, int icoLevel = DefaultGridLevel, int spectralT = 42,
                core::Workers* workers = nullptr);

// Starts the same atmosphere and gameplay over pre-evolved geology.
World makeWorld(Planet geology, double ageYears, int spectralT, core::Workers* workers = nullptr);

// Advances one atmospheric weather interval (volcanic ash/forcing, window-integrated impact ejecta
// dust, and T42 SpectralAir dynamics/moisture). Shared across boot spin-up, sync advance, and worker jobs.
void stepWorldWeather(weather::SpectralAir& air, const Planet& planet,
                      const std::vector<seismology::GeoSite>& geoSites,
                      const astronomy::Instant& instant, double dtSeconds,
                      core::Workers* workers = nullptr);

// Advances the astronomical clock, continuous planetary physics and spectral atmosphere toward `calendarSeconds`.
// Integrates complete quarter-hour weather intervals, up to `maxAirSteps` per call, retaining any lag.
// Returns true if a geological surface step updated planet elevation / sea level.
bool advanceWorld(World& world, double calendarSeconds, int maxAirSteps = 8);

// Picks a habitable coastal/land spawn direction on S^2 for a given seed.
geometry::Vec3 findSpawn(const World& world, core::Workers* workers = nullptr);

// Pure 3D ECEF query: answers geology, material (incl. ocean Water), wind, temperature, pressure,
// humidity, precipitation, dust/chemistry, gravity and Sun/Moon at any 3D point `ecefPos` (m from centre).
// Pass `precomputedCol` when the caller already evaluated `terrain::sampleTerrain` at the same horizontal direction.
WorldSample sampleWorld(const World& world, geometry::Vec3 ecefPos, int32_t* cellHint = nullptr,
                        const terrain::TerrainColumn* precomputedCol = nullptr);

// Fast surface-only query at unit direction `unitDir` (returns groundHeight, rockHeight, surface material, etc.).
WorldSample sampleSurface(const World& world, geometry::Vec3 unitDir, int32_t* cellHint = nullptr);

// Batched terrain voxel block sampler in a local orthonormal tangent frame (X=east, Y=up, Z=south).
// Thread-safe: reads only immutable `planet`. Returns Air above ground (ocean is represented via `seaLevel`).
void sampleBlock(const Planet& planet, const geometry::TangentAnchor& anchor,
                 double originX, double originY, double originZ, double step,
                 int countX, int countY, int countZ, material::Material* out);
void sampleBlock(const World& world, const geometry::TangentAnchor& anchor,
                 double originX, double originY, double originZ, double step,
                 int countX, int countY, int countZ, material::Material* out);

} // namespace derivean::planet
