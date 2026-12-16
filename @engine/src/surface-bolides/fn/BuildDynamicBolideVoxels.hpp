#pragma once

#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceBolides {

// Generates a deterministic irregular 3D rocky/metallic cluster of 8-64 physical voxels scaling with diameter.
[[nodiscard]] std::vector<BolideClusterVoxelOffset> buildBolideClusterVoxels(std::uint64_t seed,
                                                                             double projectileDiameterMeters);

// Converts a predicted bolide impact into an immutable permanent crater excavation record with radiative cooling.
[[nodiscard]] PersistentBolideCraterEdit buildPersistentBolideCraterEdit(
    const UpcomingBolideForecast& forecast, double planetRadiusMeters, double ambientSurfaceTemperatureKelvin,
    const glm::vec3& targetMatteAlbedoRgb,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog) noexcept;

// Spawns 200-900 deterministic 3D ballistic ejecta voxels following Maxwell (1977) / Housen & Holsapple (2011)
// velocity scaling and oblique azimuthal modulation matching EvaluateObliqueCraterGeometry.
void spawnBallisticEjectaVoxels(std::uint64_t planetSeed, const UpcomingBolideForecast& forecast,
                                const glm::dvec3& impactGroundWorldPositionMeters,
                                double surfaceGravityMetersPerSecondSquared, double ambientSurfaceTemperatureKelvin,
                                const glm::vec3& targetMatteAlbedoRgb,
                                const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
                                std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxelsInOut);

// Collects all active incoming 3D bolide cluster voxels and flying/settled ballistic ejecta voxels into GPU instances.
void collectDynamicSurfaceVoxelInstances(const LiveSurfaceBolideSystem& system,
                                         const glm::dvec3& observerWorldPositionMeters,
                                         std::vector<DynamicSurfaceVoxelInstance>& instancesOut);

} // namespace derivean::engine::surfaceBolides
