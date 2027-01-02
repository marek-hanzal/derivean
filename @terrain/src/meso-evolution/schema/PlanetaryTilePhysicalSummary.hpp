#pragma once

#include "meso-evolution/schema/PlanetaryOperatorWeightsSample.hpp"

namespace derivean::terrain::meso_evolution {

// Continuous aggregated physical observables sampled across one 128x128 haloed planetary tile.
// Strictly physical quantities (zero named geological entities, zero discrete biome enums).
struct PlanetaryTilePhysicalSummary {
    float tileCenterEastMeters = 0.0F;
    float tileCenterSouthMeters = 0.0F;

    float minimumElevationMeters = 0.0F;
    float meanElevationMeters = 0.0F;
    float maximumElevationMeters = 0.0F;
    float elevationReliefMeters = 0.0F;

    float seaLevelReferenceMeters = 0.0F;
    bool hasPlanetaryStandingWater = false;
    float submergedAreaFraction = 0.0F;
    float shorelineCrossingFraction = 0.0F;
    float subaerialAreaFraction = 0.0F;

    float meanSlopeGradient = 0.0F;
    float steepSlopeAreaFraction = 0.0F;
    float maximumSlopeGradient = 0.0F;

    float meanTectonicStrainRatePerSecond = 0.0F;
    float meanSignedConvergencePerSecond = 0.0F;
    float meanCrustalThicknessMeters = 35000.0F;
    float meanBrittleDamage = 0.0F;
    float meanLithosphereFabricStrength = 0.0F;

    float meanSurfaceTemperatureKelvin = 288.15F;
    float minimumSurfaceTemperatureKelvin = 288.15F;
    float meanBudykoAridityIndex = 1.0F;
    float meanRunoffDischargeCubicMetersPerSecond = 0.0F;
    float meanPrecipitationRateMetersPerSecond = 0.0F;
    float meanSnowMassKilogramsPerSquareMeter = 0.0F;
    float meanGlacialErosionDepthMeters = 0.0F;

    float meanMaficFraction = 0.0F;
    float meanFelsicFraction = 0.0F;
    float meanCarbonateFraction = 0.0F;
    float meanEvaporiteThicknessMeters = 0.0F;
    float meanSiliciclasticThicknessMeters = 0.0F;
    float meanSedimentLithificationFraction = 0.0F;
    float meanSoilThicknessMeters = 0.0F;
    float meanExtrusiveEdificeThicknessMeters = 0.0F;
    float maximumThermalFluxWattsPerSquareMeter = 0.0F;
    float meanWaveHeightMeters = 0.0F;

    // #687 regional atmospheric circulation projected onto chart (east, south) axes.
    float prevailingWindEastMetersPerSecond = 0.0F;
    float prevailingWindSouthMetersPerSecond = 0.0F;
    float meanPrevailingWindSpeedMetersPerSecond = 0.0F;

    // #687 rare preserved circular impact structure metrics across the tile.
    float maximumPreservedImpactBasinWeight = 0.0F;
    float maximumPreservedImpactBasinRadiusMeters = 0.0F;

    // #661 regional structural grain & watershed metrics projected onto chart axes.
    float regionalStrikeAxisEast = 1.0F;
    float regionalStrikeAxisSouth = 0.0F;
    float meanOrogenicBeltEnvelope = 0.0F;
    float meanWatershedConvergence = 0.0F;
    float meanMacroStructuralIntensity = 0.0F;

    // Continuous 12-channel per-cell operator-space maxima sampled across the 128x128 tile grid.
    bool hasPerCellOperatorWeightMaps = false;
    PlanetaryOperatorWeightsSample maximumOperatorWeights{};

    [[nodiscard]] bool operator==(const PlanetaryTilePhysicalSummary&) const = default;
};

} // namespace derivean::terrain::meso_evolution
