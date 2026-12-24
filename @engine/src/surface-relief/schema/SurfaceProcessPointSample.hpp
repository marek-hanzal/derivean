#pragma once

namespace derivean::engine::surfaceExplorer {

// Compact barycentric-interpolated (or per-corner cached) continuous physical process weights for a surface point.
struct SurfaceProcessPointSample {
    float felsicSilicateFraction = 0.0f;
    float surfaceIronMassFraction = 0.0f;
    float brittleDamage = 0.0f;
    float maximumIncidentEdgeDamage = 0.0f;
    float signedConvergencePerSecond = 0.0f;
    float macroSlopeMagnitude = 0.0f;
    float grossPrecipitationMetersPerSecond = 0.0f;
    float budykoAridityIndex = 100.0f;
    float runoffDischargeCubicMetersPerSecond = 0.0f;
    float closedBasinEvaporiteIndex = 0.0f;
    float equilibriumSnowIceFraction = 0.0f;
    float equilibriumGlacierFraction = 0.0f;
    float sandAccumulationPotential = 0.0f;
    float deflationLagPotential = 0.0f;
    float windSpeedTenMetersPerSecond = 0.0f;
};

} // namespace derivean::engine::surfaceExplorer
