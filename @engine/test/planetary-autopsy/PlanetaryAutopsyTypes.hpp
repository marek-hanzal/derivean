#pragma once

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <string>

namespace derivean::engine::test::planetaryAutopsy {

struct HypsometricBimodalityMetrics {
    double referenceSeaLevelMeters = 0.0;
    double dryLandAreaFraction = 0.0;
    double oceanicAreaFraction = 0.0;
    double continentalShelfAreaFraction = 0.0;
    double oceanModeMeanMeters = 0.0;
    double oceanModeStandardDeviationMeters = 0.0;
    double continentalModeMeanMeters = 0.0;
    double continentalModeStandardDeviationMeters = 0.0;
    double ashmanBimodalityIndex = 0.0;
    double modalSeparationMeters = 0.0;
    double continentalSlopeGradientMetersPerAreaUnit = 0.0;
    double unimodalGaussianSlopeMetersPerAreaUnit = 0.0;
    double slopeRatioOverGaussian = 0.0;
    double histogramValleyToPeakRatio = 1.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
};

struct ContinentCoastlineMetrics {
    std::uint32_t connectedLandmassCount = 0U;
    std::uint32_t majorContinentCount = 0U;
    double largestContinentAreaFraction = 0.0;
    // Spherical isoperimetric quotient Q = 4*pi*A*(1 - A/(4*pi*R^2)) / P^2 (Osserman 1978; docs/credits.md).
    // Evaluated on discrete hexagonal/pentagonal Voronoi cell boundaries, where Cauchy-Crofton discretization of a
    // smooth spherical cap yields an upper ceiling near (pi / 4)^2 ~= 0.617 rather than 1.0.
    double areaWeightedIsoperimetricQuotient = 0.0;
    double minimumMajorIsoperimetricQuotient = 0.0;
    double maximumMajorIsoperimetricQuotient = 0.0;
    double coastlineFractalDimension = 1.0;
    double coastlineFractalSquaredCorrelation = 0.0;
    double minimumBoxScaleKilometers = 0.0;
    double maximumBoxScaleKilometers = 0.0;
    double activeSubductionMarginFraction = 0.0;
    double passiveMarginFraction = 0.0;
    double continentalDomeRadialityIndex = 0.0;
    bool measuredOnFelsicPlatforms = false;
};

struct OrogenicRidgeCoherenceMetrics {
    double mountainBeltMeanCoherence = 0.0;
    double mountainBeltMedianCoherence = 0.0;
    std::uint32_t mountainBeltSampleCount = 0U;
    double spreadingRidgeMeanCoherence = 0.0;
    double spreadingRidgeMedianCoherence = 0.0;
    std::uint32_t spreadingRidgeSampleCount = 0U;
    double oceanicAgeGradientCoherence = 0.0;
    std::uint32_t oceanicAgeSampleCount = 0U;
    double tectonicStrainBeltCoherence = 0.0;
    std::uint32_t tectonicStrainSampleCount = 0U;
    double isotropicControlNoiseCoherence = 0.0;
};

struct RadialStampAndSpikeMetrics {
    std::uint32_t volcanicProvinceCount = 0U;
    double volcanicMeanAzimuthalAnisotropy = 0.0;
    double volcanicMinimumAzimuthalAnisotropy = 0.0;
    std::uint32_t survivingMacroCraterCount = 0U;
    double maximumSurvivingCraterReliefMeters = 0.0;
    double meanSurvivingCraterDegradationFraction = 0.0;
    double matureCraterMeanAzimuthalAnisotropy = 0.0;
    std::uint32_t isolatedSpikeCount = 0U;
    std::uint32_t worstSpikeColumnIndex = 0U;
    double worstSpikeLatitudeDegrees = 0.0;
    double worstSpikeLongitudeDegrees = 0.0;
    double worstSpikeElevationMeters = 0.0;
    double worstSpikeNeighborDeltaMeters = 0.0;
    std::string worstSpikeBoreholeSummary;
};

struct ThreeBandTerrainAuditMetrics {
    double smoothSlopeLatitudeDegrees = 0.0;
    double smoothSlopeLongitudeDegrees = 0.0;
    double smoothSlopeElevationMeters = 0.0;
    double smoothSlopeGradient = 0.0;
    double bandASmoothSlopeMaximumResidualMeters = 0.0;
    double bandASecondDifferencePeriodicPeakRatio = 0.0;
    std::uint32_t bandASmoothVertexCount = 0U;
    std::uint32_t bandASmoothTransectSampleCount = 0U;
    std::uint32_t bandAContourTerraceStepCount = 0U;
    std::uint32_t bandAVoxelStairCount = 0U;
    double bandABThreeKilometerSeamMaximumGapMeters = 0.0;
    double bandBCSixtyFiveKilometerSeamMaximumGapMeters = 0.0;
    double bandCHorizonPeakRetentionFraction = 0.0;
    double mountainPeakLatitudeDegrees = 0.0;
    double mountainPeakLongitudeDegrees = 0.0;
    double mountainPeakElevationMeters = 0.0;
    glm::dvec3 mountainPeakDirectionUnit{1.0, 0.0, 0.0};
    double outcropLatitudeDegrees = 0.0;
    double outcropLongitudeDegrees = 0.0;
    double outcropElevationMeters = 0.0;
    glm::dvec3 outcropDirectionUnit{1.0, 0.0, 0.0};
};

struct SeedAutopsyReport {
    std::uint64_t seed = 0U;
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t columnCount = 0U;
    double planetaryAgeMillionYears = 0.0;
    double evolutionElapsedSeconds = 0.0;
    HypsometricBimodalityMetrics hypsometry{};
    ContinentCoastlineMetrics continents{};
    OrogenicRidgeCoherenceMetrics coherence{};
    RadialStampAndSpikeMetrics stampsAndSpikes{};
    ThreeBandTerrainAuditMetrics threeBandTerrain{};
};

} // namespace derivean::engine::test::planetaryAutopsy
