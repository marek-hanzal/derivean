#pragma once

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

// Nearest legal height across the whole cylinder. A moving player still needs clearance to get there.
[[nodiscard]] double fitSurfaceFootprintMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                               const SurfaceRelief& relief, double feetElevationMeters) noexcept;

[[nodiscard]] bool fitsSurfaceFootprint(const SurfaceExplorer& explorer, double radiusMeters,
                                        const SurfaceRelief& relief, double feetElevationMeters) noexcept;

// The collision result is measured from the reference sphere, even across a chart change.
void applySurfaceContact(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                         double feetElevationMeters, bool refitFootprint) noexcept;

} // namespace derivean::engine::surfaceExplorer
