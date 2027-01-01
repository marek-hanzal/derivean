#pragma once

#include "surface-inspection/schema/SurfacePointInspectionQuery.hpp"
#include "surface-inspection/schema/SurfacePointInspectionReport.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::engine::surfaceInspection {

// Pure read-only deterministic provenance query assembling all 4 inspection sections (Location & Mesh, Meso &
// Archetype, Material & State, and Catalog / Repro isolation keys) over committed surface state.
[[nodiscard]] SurfacePointInspectionReport buildSurfacePointInspectionReport(
    const SurfacePointInspectionQuery& query, const surfaceExplorer::SurfaceRelief* relief);

} // namespace derivean::engine::surfaceInspection
