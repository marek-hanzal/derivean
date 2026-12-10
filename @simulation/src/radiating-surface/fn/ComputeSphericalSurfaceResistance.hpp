#pragma once

namespace derivean::simulation::radiatingSurface {

// Exact steady conduction between concentric spherical faces, per square metre of the outer surface.
[[nodiscard]] constexpr double computeSphericalSurfaceResistance(double midpointDepthMeters, double surfaceRadiusMeters,
                                                                 double conductivityWattsPerMeterKelvin) noexcept {
    const double midpointRadiusRatio = 1.0 - midpointDepthMeters / surfaceRadiusMeters;
    return midpointDepthMeters / (conductivityWattsPerMeterKelvin * midpointRadiusRatio);
}

} // namespace derivean::simulation::radiatingSurface
