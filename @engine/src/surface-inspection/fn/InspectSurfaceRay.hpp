#pragma once

#include "surface-inspection/schema/SurfacePointInspectionQuery.hpp"
#include "surface-inspection/schema/SurfaceRayHit.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::engine::surfaceInspection {

// Read-only deterministic ray intersection against Band A 3D SDF (near-field), live GPU Meso heightfield delta,
// analytical far-field / relief elevation, and liquid water surface up to 50 km (configurable up to 250 km).
[[nodiscard]] SurfaceRayHit inspectSurfaceRay(const SurfacePointInspectionQuery& query,
                                              const surfaceExplorer::SurfaceRelief* relief) noexcept;

} // namespace derivean::engine::surfaceInspection
