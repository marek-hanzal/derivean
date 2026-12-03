#pragma once

#include "core/service/Workers.hpp"
#include "geometry/fn/TangentAnchor.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "sphere/type/SphereWorld.hpp"
#include "terrain/type/TerrainColumn.hpp"

namespace derivean::core { class Workers; }
namespace derivean::grid { struct TriangleSample; }

namespace derivean::sim {

// Evolves the sphere planet, initialises the spectral atmosphere and steps it to warm spin-up.
SphereWorld makeSphereWorld(uint64_t seed, double ageYears, int icoLevel = planet::DefaultGridLevel, int spectralT = 42, core::Workers* workers = nullptr);

// Starts the same atmosphere and gameplay over pre-evolved geology.
SphereWorld makeSphereWorld(planet::Planet geology, double ageYears, int spectralT, core::Workers* workers = nullptr);

// Advances the astronomical clock, continuous planetary physics and spectral atmosphere toward `calendarSeconds`.
// Integrates complete quarter-hour weather intervals, up to `maxAirSteps` per call, retaining any lag.
// Returns true if a geological surface step updated planet elevation / sea level.
bool advanceSphereWorld(SphereWorld& world, double calendarSeconds, int maxAirSteps = 8);

// Picks a habitable coastal/land spawn direction on S² for a given seed.
geometry::Vec3 findSphereSpawn(const SphereWorld& world, core::Workers* workers = nullptr);

// Pure 3D ECEF query: answers geology, material (incl. ocean Water), wind, temperature, pressure,
// humidity, precipitation, dust/chemistry, gravity and Sun/Moon at any 3D point `ecefPos` (m from centre).
// Pass `precomputedCol` when the caller already evaluated `terrain::sampleTerrain` at the same horizontal direction.
SphereSample sampleSphere(const SphereWorld& world, geometry::Vec3 ecefPos, int32_t* cellHint = nullptr,
                          const terrain::TerrainColumn* precomputedCol = nullptr);

// Fast surface-only query at unit direction `unitDir` (returns groundHeight, rockHeight, surface material, etc.).
SphereSample sampleSphereSurface(const SphereWorld& world, geometry::Vec3 unitDir, int32_t* cellHint = nullptr);

// Batched terrain voxel block sampler in a local orthonormal tangent frame (X=east, Y=up, Z=south).
// Thread-safe: reads only immutable `planet`. Returns Air above ground (ocean is represented via `seaLevel`).
void sampleSphereBlock(const planet::Planet& planet, const geometry::TangentAnchor& anchor,
                       double originX, double originY, double originZ, double step,
                       int countX, int countY, int countZ, material::Material* out);
void sampleSphereBlock(const SphereWorld& world, const geometry::TangentAnchor& anchor,
                       double originX, double originY, double originZ, double step,
                       int countX, int countY, int countZ, material::Material* out);

// Builds the full 3D planet globe mesh from the icosahedral triangulation (optionally parallelized across `workers`).
// Set `subdivide = false` for fast live-evolution previews directly on the simulation mesh.
GlobeMeshData buildGlobeMesh(const planet::Planet& planet, core::Workers* workers = nullptr, bool subdivide = true);
GlobeMeshData buildGlobeMesh(const SphereWorld& world, core::Workers* workers = nullptr);

} // namespace derivean::sim
