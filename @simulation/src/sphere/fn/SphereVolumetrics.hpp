#pragma once

#include "sphere/fn/SphereQuery.hpp"
#include "sphere/type/SphereVolumetrics.hpp"

#include <optional>
#include <vector>

namespace derivean::sim {

// Finds deterministic natural sandstone arches within `radiusM` of unit direction `u` on S2.
std::vector<SphereVolumetricArch> findSphereArchesNear(const SpherePlanet& planet, Vec3 u, double radiusM);

// Zero-allocation lookup of the closest deterministic sandstone arch within `radiusM` of `u`.
std::optional<SphereVolumetricArch> findNearestSphereArch(const SpherePlanet& planet, Vec3 u, double radiusM);

// Continuous signed distance (m; < 0 solid sandstone, > 0 air) for a natural arch on S2.
double archSignedDistance(const SphereVolumetricArch& arch, uint64_t seed, Vec3 u, double altitude);

// Evaluates volumetric arch voxel override: +1 solid arch material, -1 carved opening air, 0 outside envelope.
int archVoxelState(const SphereVolumetricArch& arch, uint64_t seed, Vec3 u, double altitude);

// Differential stratigraphic cliff overhang offset (m) on steep bare layered rock faces.
double beddingLedgeOffset(uint64_t seed, const SphereTerrainColumn& col, Vec3 u, double altitude);

// Isotropic dual-noise tubular karst cave passage test for soluble carbonate strata (Limestone, Chalk).
bool isKarstTunnel(uint64_t seed, Vec3 u, double altitude, double depth, double caveFloor);

} // namespace derivean::sim
