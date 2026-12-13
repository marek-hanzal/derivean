#pragma once

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

// The collision result is measured from the reference sphere, even across a chart change.
void applySurfaceContact(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                         double feetElevationMeters, bool chartChanged) noexcept;

} // namespace derivean::engine::surfaceExplorer
