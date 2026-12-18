#pragma once

#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceBolides {

// Generates a deterministic irregular 3D rocky/metallic cluster of 8-64 physical voxels scaling with diameter.
[[nodiscard]] std::vector<BolideClusterVoxelOffset> buildBolideClusterVoxels(std::uint64_t seed,
                                                                             double projectileDiameterMeters);

// Converts a predicted bolide impact into an immutable permanent crater excavation record with radiative cooling
// and Maxwell (1977) gravity-regime excavation duration.
[[nodiscard]] PersistentBolideCraterEdit buildPersistentBolideCraterEdit(
    const UpcomingBolideForecast& forecast, double planetRadiusMeters, double ambientSurfaceTemperatureKelvin,
    const glm::vec3& targetMatteAlbedoRgb, const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    double surfaceGravityMetersPerSecondSquared = 9.81) noexcept;

// Exact index range of newly spawned ejecta after any cap-driven pruning of older active fragments (E1).
struct BallisticEjectaSpawnResult {
    std::size_t firstSpawnedIndex = 0U;
    std::size_t spawnedCount = 0U;
    std::size_t prunedExistingCount = 0U;
};

// Spawns deterministic non-rotating 3D ballistic ejecta voxels following Maxwell (1977) / Housen & Holsapple (2011)
// oblique scaling with exact pre-targeted 0.25 m grid-aligned landing trajectories and dry granular angle-of-repose
// talus scheduling (0.000000 m landing snap and zero per-frame terrain queries during flight).
// Returns the exact post-pruning index range of newly appended fragments and optionally transfers any cap-pruned
// oldest in-flight fragments (never pruning pendingLiquidAbsorption entries) into prunedEjectaOut for conservative
// settlement.
BallisticEjectaSpawnResult spawnBallisticEjectaVoxels(
    std::uint64_t planetSeed, const UpcomingBolideForecast& forecast, const ExactBolideTimestamp& launchTimestamp,
    const glm::dvec3& impactGroundWorldPositionMeters, double planetRadiusMeters,
    double surfaceGravityMetersPerSecondSquared, double ambientSurfaceTemperatureKelvin,
    const glm::vec3& targetMatteAlbedoRgb, const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    const surfaceExplorer::SurfaceRelief& relief, std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxelsInOut,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* reliefSamplingOptions = nullptr,
    std::vector<ActiveBallisticEjectaVoxel>* prunedEjectaOut = nullptr);

// Collects active non-rotating grid-aligned incoming 3D bolide cluster voxels, glowing ablated wake trail voxels, and
// flying ballistic ejecta voxels into GPU instances with far-plane projection and angular visibility convergence.
void collectDynamicSurfaceVoxelInstances(const LiveSurfaceBolideSystem& system,
                                         const glm::dvec3& observerWorldPositionMeters,
                                         std::vector<DynamicSurfaceVoxelInstance>& instancesOut);

} // namespace derivean::engine::surfaceBolides
