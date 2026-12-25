#pragma once

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::engine::surfaceExplorer::fluvialCanyon {

// Default deterministic seeds (Perlin 2002; Jarzynski & Olano 2020; docs/credits.md).
inline constexpr std::uint64_t defaultSeed = 0x464C555649414C31ULL;
inline constexpr std::uint64_t warpSeedSalt = 0x9E3779B97F4A7C15ULL;
inline constexpr std::uint64_t trunkSeedSalt = 0x517CC1B727220A95ULL;
inline constexpr std::uint64_t tributarySeedSalt = 0xD6E8FEB86659FD93ULL;
inline constexpr std::uint64_t gullySeedSalt = 0xA24BAED4963EE407ULL;

// Physical solid-rock thermal and melt-fraction guards (exact 0.0 m on molten crust).
inline constexpr double moltenTemperatureLowerKelvin = 950.0;
inline constexpr double moltenTemperatureUpperKelvin = 1100.0;
inline constexpr double moltenLiquidLowerFraction = 0.01;
inline constexpr double moltenLiquidUpperFraction = 0.05;

// Base-level preservation floor and shoreline/head smooth ramp bounds.
inline constexpr double baseLevelClearanceMeters = 0.25;
inline constexpr double minimumHeadAboveBaseLevelMeters = 1.0;
inline constexpr double headActivationUpperMeters = 22.0;
inline constexpr double subaerialShoreRampUpperMeters = 8.0;

// Whipple & Tucker (1999) stream-power incision law E = K * Q^0.45 * S^0.85 (JGR Solid Earth 104(B8):17661-17674).
inline constexpr double streamPowerDischargeExponent = 0.45;
inline constexpr double streamPowerSlopeExponent = 0.85;
inline constexpr double referenceDischargeCubicMetersPerSecond = 25.0;
inline constexpr double referenceSlopeGradient = 0.008;
inline constexpr double headwaterCatchmentAreaSquareMeters = 4.0e6;
inline constexpr double glacialCatchmentAreaSquareMeters = 6.0e8;
inline constexpr double regionalReachLengthMeters = 140'000.0;
inline constexpr double inverseRegionalReachSquared = 1.0 / (regionalReachLengthMeters * regionalReachLengthMeters);
inline constexpr double referenceSlopeGradientSquared = referenceSlopeGradient * referenceSlopeGradient;
inline constexpr double depthHalfSaturationStreamPower = 1.15;
inline constexpr double maximumHeadIncisionRatio = 0.68;
inline constexpr double maximumTrunkIncisionDepthMeters = 240.0;
inline constexpr double canyonlandsAridLowerGate = 0.45;
inline constexpr double canyonlandsAridUpperGate = 0.85;
inline constexpr double canyonlandsLithifiedThicknessLowerMeters = 250.0;
inline constexpr double canyonlandsLithifiedThicknessUpperMeters = 900.0;
inline constexpr double canyonlandsHeadLowerMeters = 600.0;
inline constexpr double canyonlandsHeadUpperMeters = 1'400.0;
inline constexpr double canyonlandsMaximumTrunkIncisionDepthMeters = 820.0;
inline constexpr double canyonlandsMaximumHeadIncisionRatio = 0.72;
inline constexpr double flatPlainIncisionDepthFraction = 0.045;
inline constexpr double aridPlateauIncisionDepthWeight = 0.92;
inline constexpr double channelDrainageAreaRatioLower = 1.25;
inline constexpr double channelDrainageAreaRatioUpper = 4.50;
inline constexpr double channelDischargeLowerCubicMetersPerSecond = 35.0;
inline constexpr double channelDischargeUpperCubicMetersPerSecond = 250.0;
inline constexpr double channelSlopeLowerGradient = 0.0040;
inline constexpr double channelSlopeUpperGradient = 0.0120;
inline constexpr double channelSlopeActivationWeight = 0.65;
inline constexpr double reliefDepthLowerSlopeGradient = 0.0015;
inline constexpr double reliefDepthUpperSlopeGradient = 0.0075;
inline constexpr double canyonBenchDepthLowerMeters = 35.0;
inline constexpr double canyonBenchDepthUpperMeters = 95.0;
inline constexpr double wallExposureDepthLowerMeters = 30.0;
inline constexpr double wallExposureDepthUpperMeters = 70.0;
inline constexpr double wallExposureSlopeLowerGradient = 0.26;
inline constexpr double wallExposureSlopeUpperGradient = 0.58;
inline constexpr double canyonTalusDepthLowerMeters = 25.0;
inline constexpr double canyonTalusDepthUpperMeters = 65.0;

// Three-tier hierarchical dendritic valley network wavelengths and meander/elongation scales (Perron et al. 2008,
// 2009, JGR Earth Surface 113:F04016 & Nature 460:502-505).
inline constexpr double domainWarpWavelengthMeters = 9'500.0;
inline constexpr double inverseDomainWarpWavelength = 1.0 / domainWarpWavelengthMeters;
inline constexpr double domainWarpAmplitudeMeters = 1'650.0;
inline constexpr double trunkWavelengthMeters = 8'500.0;
inline constexpr double weakShaleTrunkWavelengthMeters = 6'500.0;
inline constexpr double lithifiedPlateauTrunkWavelengthMeters = 12'500.0;
inline constexpr double inverseTrunkWavelength = 1.0 / trunkWavelengthMeters;
inline constexpr double trunkAlongFlowFilterRatio = 0.55;
inline constexpr double trunkFlowElongationRatio = 0.14;
inline constexpr double trunkFilterVarianceGainDelta = 0.7071067811865475 - 0.5;
inline constexpr double tributaryWavelengthMeters = 2'200.0;
inline constexpr double inverseTributaryWavelength = 1.0 / tributaryWavelengthMeters;
inline constexpr double tributaryRegionalSlopeLowerGradient = 0.0025;
inline constexpr double tributaryRegionalSlopeUpperGradient = 0.0090;
inline constexpr double tributaryAridActivationWeight = 0.65;
inline constexpr double tributaryProximityNearDistance = 0.30;
inline constexpr double tributaryProximityFarDistance = 0.95;
inline constexpr double gullyWavelengthMeters = 320.0;
inline constexpr double inverseGullyWavelength = 1.0 / gullyWavelengthMeters;
inline constexpr double gullyDepthLowerMeters = 28.0;
inline constexpr double gullyDepthUpperMeters = 52.0;
inline constexpr double gullyAridCanyonDepthLowerMeters = 45.0;
inline constexpr double gullyAridCanyonDepthUpperMeters = 110.0;
inline constexpr double gullyRegionalSlopeLowerGradient = 0.0055;
inline constexpr double gullyRegionalSlopeUpperGradient = 0.0120;
inline constexpr double trunkFlowElongationMeters = 0.14 * trunkWavelengthMeters;
inline constexpr double tributaryFlowElongationMeters = 0.22 * tributaryWavelengthMeters;
inline constexpr double tributaryConfluenceCosine = 0.6156614753256583; // cosine of 52 degrees
inline constexpr double tributaryConfluenceSine = 0.7880107536067219;   // sine of 52 degrees
// Climate & structure drainage confluence angles (Seybold et al. 2017; Howard 1967; docs/credits.md).
inline constexpr double aridTributaryConfluenceDegrees = 45.0;
inline constexpr double neutralTributaryConfluenceDegrees = 56.0;
inline constexpr double humidTributaryConfluenceDegrees = 72.0;
inline constexpr double trellisTributaryConfluenceDegrees = 82.0;
inline constexpr double glacialHangingValleyTributaryRatio = 0.55;
inline constexpr double glacialErosionDepthLowerMeters = 15.0;
inline constexpr double glacialErosionDepthUpperMeters = 220.0;
inline constexpr double tributarySignSmoothingWidth = 0.08;
inline constexpr double tributarySignSmoothingSquared = tributarySignSmoothingWidth * tributarySignSmoothingWidth;

// Smooth crease floors (C^infinity thalweg curvature) and normalized half-widths across valley tiers.
inline constexpr double trunkCreaseFloor = 0.010;
inline constexpr double trunkNormalizedHalfWidth = 0.20;
inline constexpr double inverseTrunkHalfWidth = 1.0 / trunkNormalizedHalfWidth;
inline constexpr double aridCanyonWidthCompressionFactor = 2.55; // effective arid half-width = 0.20 / 2.55 = 0.078
inline constexpr double humidFloodplainFloorDistance = 0.42;
inline constexpr double humidFloodplainBankUpperDistance = 0.92;
inline constexpr double valleyFloorFlatteningInnerDistance = 0.32;
inline constexpr double valleyFloorFlatteningOuterDistance = 0.58;
inline constexpr double valleyFloorAlluvialSlopeLowerGradient = 0.0040;
inline constexpr double valleyFloorAlluvialSlopeUpperGradient = 0.0140;
inline constexpr double valleyFloorAggradationAttenuation = 0.80;
inline constexpr double valleyFloorAggradationPositiveReliefScaleMeters = 12.0;
inline constexpr double valleyFloorAggradationShoreLowerMeters = 18.0;
inline constexpr double valleyFloorAggradationShoreUpperMeters = 65.0;
inline constexpr double tributaryCreaseFloor = 0.012;
inline constexpr double tributaryNormalizedHalfWidth = 0.14;
inline constexpr double inverseTributaryHalfWidth = 1.0 / tributaryNormalizedHalfWidth;
inline constexpr double gullyCreaseFloor = 0.016;
inline constexpr double gullyNormalizedHalfWidth = 0.15;
inline constexpr double inverseGullyHalfWidth = 1.0 / gullyNormalizedHalfWidth;
inline constexpr double gullyPecletLowerThreshold = 2.20;
inline constexpr double gullyPecletUpperThreshold = 4.80;
inline constexpr double gullyMaximumRelativeDepth = 0.14;
inline constexpr double gullyMaximumAbsoluteDepthMeters = 18.0;

// Continuous arid terraced canyon, humid floodplain V-valley, and parabolic glacial U-trough shaping bounds
// (Harbor 1992, GSA Bulletin 104:1364-1375).
inline constexpr double aridCanyonLowerAridity = 0.95;
inline constexpr double aridCanyonUpperAridity = 2.40;
inline constexpr double aridCanyonLowerHeadMeters = 60.0;
inline constexpr double aridCanyonUpperHeadMeters = 320.0;
inline constexpr double humidValleyLowerAridity = 0.75;
inline constexpr double humidValleyUpperAridity = 1.90;
inline constexpr double glacialTroughLowerFraction = 0.15;
inline constexpr double glacialTroughUpperFraction = 0.65;
inline constexpr double glacialWidthExpansionFactor = 1.28;
inline constexpr double inverseGlacialWidthExpansion = 1.0 / glacialWidthExpansionFactor;

// Stratigraphic caprock rock benches and nonlinear Coulomb talus scree thresholds (Roering, Kirchner & Dietrich 1999,
// Water Resources Research 35(3):853-870; Carson & Kirkby 1972).
inline constexpr double majorBenchWavelengthMeters = 55.0;
inline constexpr double benchPhaseRadiansPerMeter = 6.283185307179586476925286766559 / majorBenchWavelengthMeters;
inline constexpr double majorBenchAmplitudeMeters = 2.8;
inline constexpr double majorHarmonicWeight = 0.12;
inline constexpr double minorBenchAmplitudeMeters = 0.55;
inline constexpr double regionalDipAmplitudeMeters = 32.0;
inline constexpr double supergroupStratigraphyWavelengthMeters = 180.0;
inline constexpr double majorFormationStratigraphyWavelengthMeters = 62.0;
inline constexpr double minorLedgeStratigraphyWavelengthMeters = 17.0;
inline constexpr double supergroupBenchAmplitudeMeters = 12.5;
inline constexpr double majorFormationBenchAmplitudeMeters = 4.2;
inline constexpr double minorLedgeBenchAmplitudeMeters = 0.95;
inline constexpr std::uint64_t stratigraphySupergroupSeedSalt = 0x4A19C3E7B5D20111ULL;
inline constexpr std::uint64_t stratigraphyMajorSeedSalt = 0x8F2B6D14E39A0222ULL;
inline constexpr std::uint64_t stratigraphyMinorSeedSalt = 0xC5E17A89043F0333ULL;
inline constexpr double benchBaseLevelLowerMeters = 4.0;
inline constexpr double benchBaseLevelUpperMeters = 14.0;
inline constexpr double cliffCaprockLowerSlope = 0.42;
inline constexpr double cliffCaprockUpperSlope = 0.72;
inline constexpr double cliffTalusLowerSlope = 0.35;
inline constexpr double cliffTalusPeakSlope = 0.52;
inline constexpr double cliffTalusCriticalSlope = 0.68;
inline constexpr double cliffTalusSheerSlope = 1.10;

// Optical wetness temperature bounds and reference discharge scale [m^3/s] for riparian corridor moisture boost.
inline constexpr double riparianFreezingLowerKelvin = 266.0;
inline constexpr double riparianFreezingUpperKelvin = 274.0;
inline constexpr double riparianReferenceDischarge = 25.0;
inline constexpr double inverseLogarithmOnePlusRiparianReference = 0.30692767658643214; // 1 / ln(1 + 25)

// 32-byte aligned compile-time branchless isotropic zero-mean 16-direction gradient table (Perlin 2002).
[[nodiscard]] consteval std::array<glm::dvec4, 16U> buildIsotropicUnitGradientTable() noexcept {
    constexpr double inverseSquareRootTwo = 0.7071067811865475;
    constexpr double inverseSquareRootThree = 0.5773502691896257;
    std::array<glm::dvec4, 16U> table{};
    for (std::uint32_t selector = 0U; selector < 16U; ++selector) {
        const double first = (selector & 1U) == 0U ? 1.0 : -1.0, second = (selector & 2U) == 0U ? 1.0 : -1.0;
        table[selector] =
            selector < 4U
                ? glm::dvec4{first * inverseSquareRootTwo, second * inverseSquareRootTwo, 0.0, 0.0}
                : (selector < 8U
                       ? glm::dvec4{first * inverseSquareRootTwo, 0.0, second * inverseSquareRootTwo, 0.0}
                       : (selector < 12U
                              ? glm::dvec4{0.0, first * inverseSquareRootTwo, second * inverseSquareRootTwo, 0.0}
                              : glm::dvec4{first * inverseSquareRootThree, second * inverseSquareRootThree,
                                           first * second * inverseSquareRootThree, 0.0}));
    }
    return table;
}

alignas(32) inline constexpr std::array<glm::dvec4, 16U> isotropicUnitGradientTable = buildIsotropicUnitGradientTable();

} // namespace derivean::engine::surfaceExplorer::fluvialCanyon
