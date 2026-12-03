#pragma once

#include "geometry/fn/TangentAnchor.hpp"
#include "core/service/Workers.hpp"
#include "sphere/type/SphereWorld.hpp"

#include "ocean/constant/SeaLevel.hpp"
namespace derivean::core { class Workers; }
namespace derivean::grid { struct TriangleSample; }

namespace derivean::sim {

// Thread-safe terrain column summary evaluated purely from the immutable SpherePlanet.
struct SphereTerrainColumn {
    double ground{};
    double rock{};
    double cover{};
    double seaLevel{};
    double geotherm{};
    double digFloor{};
    material::Material surface{material::Material::Bedrock};
    petrology::Basement basement{petrology::Basement::Oceanic};
    double felsicM{};  // solid felsic rock over mafic basement
    double basaltM{};
    double felsicIntrusionM{}; // molten intrusive felsic rock beneath the solid crust
    double maficIntrusionM{};
    double residueM{}; // compacted eclogite at the base of the crust
    double geologicalLavaM{}; // retained extrusive melt at the top of the column
    double slope{};    // dimensionless tangent slope |∇h| in m/m (= tan(angle))
    double valley{};   // 0..1 fluvial valley floor index
    double ridge{};    // 0..1 sharp crest / alpine arête index
    bool oceanConnected{true}; // false inside landlocked continental interiors (dry sub-0 basins & canyons)
    double temperatureK{288.15}; // local annual mean temperature (K) at ground elevation (DREV-032)
    double precipitation{0.8};   // local annual precipitation (m/yr) driving soil weathering & karst dissolution
    double freshwaterLevel{ocean::DryWaterLevel}; // inland standing water surface elevation (m)
    double riverLevel{ocean::DryWaterLevel};      // running channel surface elevation (m)
    geometry::Vec3 riverVelocity{};                  // m/s tangent channel velocity in ECEF
    double riverDischarge{};      // persisted fluvial drainage discharge Q (m³/yr; DREV-014)
    bool marinePool{};           // inland water retained from a marine spill
    volcanism::VolcanicDepositSample volcanicDeposit;
    material::Material preVolcanicSurface{material::Material::Air};
    double preVolcanicCoverM{};
    double primordialSilicaMassFraction{};
    double primordialMeltFraction{};
    double primordialExposure{1.0}; // continuous [0..1] melt exposure (0.5 = crust/magma shoreline)
    double primordialCrustM{};
    double impactHeatK{};        // K residual surface heating from cooling impact melt sheet (Carslaw & Jaeger 1959)
};

// Applies contact alteration to the original floor material, including an edited substrate.
material::Material volcanicContactMaterial(material::Material material, double altitude, const SphereTerrainColumn& column);

// Height of the liquid boundary below the air, or DryWaterLevel for a dry column.
double sphereWaterSurface(const SphereTerrainColumn& column);
// The local saline surface, including retained seawater at its own head.
double sphereMarineSurface(const SphereTerrainColumn& column);

// Unified snow cover fraction [0..1] shared identically by SphereQuery (3D terrain cover & Snow/Ice),
// GlobeMesh (3D globe map), and SphereClouds (snowline parity).
double sphereSnowCover(double tempK, double aboveSea, double slope, double precip);

// Evolves the sphere planet, initialises the spectral atmosphere and steps it to warm spin-up.
SphereWorld makeSphereWorld(uint64_t seed, double ageYears, int icoLevel = planet::DefaultGridLevel, int spectralT = 42, core::Workers* workers = nullptr);

// Starts the same atmosphere and gameplay over pre-evolved geology.
SphereWorld makeSphereWorld(planet::Planet geology, double ageYears, int spectralT, core::Workers* workers = nullptr);

// Fixed quarter-hour weather advection/convection substep interval.
inline constexpr double WeatherStepSeconds = 15.0 * 60.0;

// Advances the astronomical clock, continuous planetary physics and spectral atmosphere toward `calendarSeconds`.
// Integrates complete quarter-hour weather intervals, up to `maxAirSteps` per call, retaining any lag.
// Returns true if a geological surface step updated planet elevation / sea level.
bool advanceSphereWorld(SphereWorld& world, double calendarSeconds, int maxAirSteps = 8);

// Picks a habitable coastal/land spawn direction on S² for a given seed.
geometry::Vec3 findSphereSpawn(const SphereWorld& world, core::Workers* workers = nullptr);


// Lock-free terrain column evaluation on S² (reads immutable SpherePlanet only).
// `filterMeters` > 0 applies smooth analytic Nyquist low-pass filtering for coarse LOD grids.
SphereTerrainColumn sampleSphereTerrain(const planet::Planet& planet, geometry::Vec3 unitDir, int32_t* cellHint = nullptr,
                                        double filterMeters = 0.0);
SphereTerrainColumn sampleSphereTerrain(const planet::Planet& planet, const grid::TriangleSample& tri, geometry::Vec3 unitDir,
                                        double filterMeters = 0.0, int32_t coarseFace = -1);

// Solid terrain material at `(unitDir, altitude)` from a pre-evaluated terrain column (Air above ground).
material::Material sphereSolidAt(const planet::Planet& planet, const SphereTerrainColumn& col, geometry::Vec3 unitDir, double altitude);

// Underlying solid bedrock material beneath surface cover for charts/stratigraphy (never Air or soil cover; DREV-032).
material::Material sphereBedrockAt(const planet::Planet& planet, const SphereTerrainColumn& col, geometry::Vec3 unitDir);

// Pure 3D ECEF query: answers geology, material (incl. ocean Water), wind, temperature, pressure,
// humidity, precipitation, dust/chemistry, gravity and Sun/Moon at any 3D point `ecefPos` (m from centre).
// Pass `precomputedCol` when the caller already evaluated `sampleSphereTerrain` at the same horizontal direction.
SphereSample sampleSphere(const SphereWorld& world, geometry::Vec3 ecefPos, int32_t* cellHint = nullptr,
                          const SphereTerrainColumn* precomputedCol = nullptr);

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
