#pragma once

namespace derivean::engine::surfaceExplorer {

// Compact barycentric-interpolated (or per-corner cached) continuous physical process weights for a surface point.
struct SurfaceProcessPointSample {
    float felsicSilicateFraction = 0.0f;
    float surfaceIronMassFraction = 0.0f;
    float basaltFreshness = 0.0f;
    float coarseSiliciclasticThicknessMeters = 0.0f;
    float fineSiliciclasticThicknessMeters = 0.0f;
    float carbonateThicknessMeters = 0.0f;
    float biogenicCarbonateThicknessMeters = 0.0f;
    float evaporiteThicknessMeters = 0.0f;
    float sedimentLithificationFraction = 0.0f;
    float maficVolcanicEdificeThicknessMeters = 0.0f;
    float felsicVolcanicEdificeThicknessMeters = 0.0f;
    float glacialErosionDepthMeters = 0.0f;
    float soilThicknessMeters = 0.0f;
    float vegetationBiomassKilogramsPerSquareMeter = 0.0f;
    float brittleDamage = 0.0f;
    float maximumIncidentEdgeDamage = 0.0f;
    float signedConvergencePerSecond = 0.0f;
    float macroSlopeMagnitude = 0.0f;
    float topographicReliefSlope = 0.0f;
    float topographicLaplacianPerMeter = 0.0f;
    float drainageAreaRatio = 1.0f;
    float grossPrecipitationMetersPerSecond = 0.0f;
    float budykoAridityIndex = 100.0f;
    float runoffDischargeCubicMetersPerSecond = 0.0f;
    float closedBasinEvaporiteIndex = 0.0f;
    float equilibriumSnowIceFraction = 0.0f;
    float equilibriumGlacierFraction = 0.0f;
    float sandAccumulationPotential = 0.0f;
    float deflationLagPotential = 0.0f;
    float windSpeedTenMetersPerSecond = 0.0f;
    float crustalThicknessMeters = 7'000.0f;
    float deviatoricShearRatePerSecond = 0.0f;
    float principalStrikeEast = 1.0f;
    float principalStrikeNorth = 0.0f;
    float principalStrikeCoherence = 1.0f;
    float scarpPolarityCrossStrike = 0.0f;
    float topographicGradientEast = 0.0f;
    float topographicGradientNorth = 0.0f;
    float downhillFlowEast = 0.0f;
    float downhillFlowNorth = 0.0f;
    float windEastMetersPerSecond = 0.0f;
    float windNorthMetersPerSecond = 0.0f;
    float aerodynamicDragLengthMeters = 0.5f;
    float oxygenPartialPressurePascals = 0.0f;
};

} // namespace derivean::engine::surfaceExplorer
