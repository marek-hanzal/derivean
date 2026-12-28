#pragma once

#include <cstdint>

namespace derivean::engine::planetView {

// Full causal point attribution explaining why a planetary surface point has its observed elevation, lithology,
// hydrology, climate, optics, and 3D landform drivers directly from authoritative state.
struct SurfaceCausalAttribution {
    // Elevation and tectonic structure.
    double macroElevationMeters = 0.0;
    double flexuralDeflectionMeters = 0.0;
    double multiscaleReliefDeltaMeters = 0.0;
    double tectonicReliefDeltaMeters = 0.0;
    double fluvialReliefDeltaMeters = 0.0;
    double glacialVolcanicReliefDeltaMeters = 0.0;
    double coastalAeolianReliefDeltaMeters = 0.0;
    double crustAgeSeconds = 0.0;
    double lithosphereThicknessMeters = 0.0;
    double cratonicKeelThicknessMeters = 0.0;
    double brittleDamage = 0.0;
    double strainRatePerSecond = 0.0;
    double signedConvergencePerSecond = 0.0;
    double plateSpeedMetersPerSecond = 0.0;
    double slabPullLoadKilogramsPerSquareMeter = 0.0;

    // Rock-cycle lithology and provenance.
    double coarseSiliciclasticThicknessMeters = 0.0;
    double fineSiliciclasticThicknessMeters = 0.0;
    double carbonateThicknessMeters = 0.0;
    double biogenicCarbonateThicknessMeters = 0.0;
    double evaporiteThicknessMeters = 0.0;
    double sedimentLithificationFraction = 0.0;
    double maficVolcanicEdificeThicknessMeters = 0.0;
    double felsicVolcanicEdificeThicknessMeters = 0.0;
    double glacialErosionDepthMeters = 0.0;
    double impactFluencePerSquareKilometer = 0.0;
    double impactBurialDepthMeters = 0.0;

    // Hydrosphere, climate, and sediment / ocean transport.
    double waterDepthMeters = 0.0;
    double surfaceIceFraction = 0.0;
    double grossPrecipitationMetersPerSecond = 0.0;
    double potentialEvaporationMetersPerSecond = 0.0;
    double budykoAridityIndex = 0.0;
    double runoffDischargeCubicMetersPerSecond = 0.0;
    double equilibriumSnowIceFraction = 0.0;
    double equilibriumGlacierFraction = 0.0;
    double significantWaveHeightMeters = 0.0;
    double windSpeedTenMetersPerSecond = 0.0;
    double windEastMetersPerSecond = 0.0;
    double windNorthMetersPerSecond = 0.0;
    double oceanVelocityEastMetersPerSecond = 0.0;
    double oceanVelocityNorthMetersPerSecond = 0.0;
    double ekmanUpwellingVelocityMetersPerSecond = 0.0;
    double oceanHeatConvergenceWattsPerSquareMeter = 0.0;
    double sandAccumulationPotential = 0.0;
    double deflationLagPotential = 0.0;

    // Planetary atmosphere and biogeochemical redox state.
    double oxygenPartialPressurePascals = 0.0;
    double ozoneColumnDobsonUnits = 0.0;
    double buriedOrganicCarbonMassKilograms = 0.0;
    double crustalOxidizedOxygenMassKilograms = 0.0;
    double soilThicknessMeters = 0.0;
    double vegetationBiomassKilogramsPerSquareMeter = 0.0;
    double leafAreaIndex = 0.0;
    double canopyCoverFraction = 0.0;

    // 3D surface reconstruction and optics drivers.
    double canyonWallExposure = 0.0;
    double seaCliffExposureWeight = 0.0;
    double duneSandWeight = 0.0;
    double glacialCirqueWallWeight = 0.0;
    double glacialMoraineWeight = 0.0;
    double volcanicConeWeight = 0.0;
    double volcanicCalderaWeight = 0.0;
    double exposedBedrockBoost = 0.0;
    double matteAlbedoRed = 0.0;
    double matteAlbedoGreen = 0.0;
    double matteAlbedoBlue = 0.0;
    double surfaceRoughness = 0.0;
    double surfaceWetness = 0.0;
    double snowIceCover = 0.0;
    double exposedBedrockStrata = 0.0;

    // 16 m stratified mesoscale horizon exposure, perched groundwater table, and valley-wall seepage face.
    std::uint32_t exposedStratigraphicHorizonIndex = 0U;
    double exposedHorizonPorosityFraction = 0.0;
    double exposedHorizonCementationFraction = 1.0;
    double exposedHorizonBrittleDamageFraction = 0.0;
    double subsurfaceFluidTableHeadMeters = 0.0;
    double subsurfaceSaturatedThicknessMeters = 0.0;
    double seepageFaceDischargeCubicMetersPerSecond = 0.0;
    double seepageFaceWetnessWeight = 0.0;
    double breaklineSharpnessWeight = 0.0;
    bool hasActiveOutcropSeepage = false;
    bool usedMesoscaleStratifiedSolver = false;
};

} // namespace derivean::engine::planetView
