#pragma once

#include "surface-explorer/schema/SurfaceEyeVerticalBounds.hpp"

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

// Nearest legal height across the whole cylinder. A moving player still needs clearance to get there.
[[nodiscard]] double fitSurfaceFootprintMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                               const SurfaceRelief& relief, double feetElevationMeters) noexcept;

[[nodiscard]] bool fitsSurfaceFootprint(const SurfaceExplorer& explorer, double radiusMeters,
                                        const SurfaceRelief& relief, double feetElevationMeters) noexcept;

// Computes legal vertical visual eye offset bounds from footprint floors and overhang ceilings.
[[nodiscard]] SurfaceEyeVerticalBounds computeSurfaceEyeVerticalBounds(const SurfaceExplorer& explorer,
                                                                       double radiusMeters,
                                                                       const SurfaceRelief* relief) noexcept;

// The collision result is measured from the reference sphere, even across a chart change.
void applySurfaceContact(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                         double feetElevationMeters, bool refitFootprint,
                         bool allowNonBlockingGroundSample = false) noexcept;

} // namespace derivean::engine::surfaceExplorer
