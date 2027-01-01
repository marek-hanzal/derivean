#pragma once

namespace derivean::engine::surfaceExplorer {

// Split solid-bed and liquid-surface support elevations [m above the reference sphere] sampled at one surface
// direction, so ray queries can tell which interface a camera ray strikes first.
struct FarFieldSupportColumnSample {
    double solidElevationMeters = 0.0;
    double fluidSurfaceElevationMeters = 0.0;
    bool hasFluidSurface = false;
    bool planetaryArchetypeSurface = false;

    [[nodiscard]] double supportElevationMeters() const noexcept {
        return (hasFluidSurface && fluidSurfaceElevationMeters > solidElevationMeters) ? fluidSurfaceElevationMeters
                                                                                       : solidElevationMeters;
    }
};

} // namespace derivean::engine::surfaceExplorer
