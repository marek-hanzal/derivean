#pragma once

#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "surface-relief/schema/LocatedPlanetaryDelaunayTriangle.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] SurfaceMaterialSample buildPlanetaryMaterialSample(
    const PlanetarySurfaceRelief& relief, const UnifiedCrustalPointEvaluation& evaluated,
    const LocatedPlanetaryDelaunayTriangle& located) noexcept;

} // namespace derivean::engine::surfaceExplorer
