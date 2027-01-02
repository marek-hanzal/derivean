#pragma once

#include "branchless-math/fn/CompileTimeMathematics.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {

struct SmoothRampBounds {
    double lowerEdge = 0.0;
    double upperEdge = 1.0;
};

struct SmoothBandBounds {
    double lowerStart = 0.0;
    double lowerEnd = 1.0;
    double upperStart = 1.0;
    double upperEnd = 2.0;
};

struct AeolianDuneScaleParameters {
    double wavelengthMultiplier = 1.0;
    double latticeCellMeters = 2'400.0;
    double skewness = 0.48;
    double amplitudeSlopeFactor = 0.044;
    double maximumHalfAmplitudeMeters = 6.0;
    double strengthExponent = 1.0;
    double warpWavelengthMeters = 180.0;
    double warpPhaseRadians = 0.85;
    std::uint64_t phasorSeedSalt = 0U;
    std::uint64_t warpSeedSalt = 0U;
};

// Coastal littoral geomorphology bounds & continuous physical parameters (Dean 1991, J. Coastal Res. 7(1):53-84;
// Sunamura 1992, Geomorphology of Rocky Coasts, Wiley; docs/credits.md).
inline constexpr SmoothBandBounds littoralElevationBand{-45.0, -30.0, 70.0, 95.0};
inline constexpr SmoothBandBounds planformElevationBand{-42.0, -28.0, 32.0, 58.0};
inline constexpr SmoothBandBounds shorePlatformElevationBand{-4.0, -1.0, 1.4, 3.0};
inline constexpr SmoothBandBounds seaCliffElevationBand{1.8, 18.0, 30.0, 96.0};
inline constexpr SmoothBandBounds seaCliffFaceElevationBand{1.2, 3.2, 11.5, 17.0};
inline constexpr SmoothBandBounds seaCliffPlanformContourBand{-0.8, 2.0, 10.5, 17.5};
inline constexpr SmoothBandBounds seaCliffWallRiseElevationBand{1.8, 3.8, 9.5, 14.5};
inline constexpr SmoothBandBounds deanShelfDepthBand{0.0, 0.4, 7.5, 14.0};
inline constexpr SmoothBandBounds beachBermElevationBand{0.0, 1.4, 2.8, 7.5};
inline constexpr SmoothBandBounds beachSandMaskElevationBand{-14.0, -4.0, 3.5, 9.0};

inline constexpr SmoothRampBounds planformSlopeBonusRamp{0.0015, 0.012};
inline constexpr SmoothRampBounds cliffWaveEnergyRamp{0.6, 3.2};
inline constexpr SmoothRampBounds cliffSlopeGradientRamp{0.0018, 0.012};
inline constexpr SmoothRampBounds cliffForcingWaveRamp{0.35, 0.85};
inline constexpr SmoothRampBounds cliffForcingSlopeRamp{0.004, 0.012};
inline constexpr SmoothRampBounds cliffWaveHeightBonusRamp{0.6, 3.5};
inline constexpr SmoothRampBounds seaCliffCragGateRamp{0.25, 0.55};
inline constexpr SmoothRampBounds beachBermWaveBonusRamp{0.2, 2.0};
inline constexpr SmoothRampBounds moltenTemperatureRamp{950.0, 1'100.0};
inline constexpr SmoothRampBounds moltenLiquidFractionRamp{0.01, 0.05};
inline constexpr SmoothRampBounds aeolianSnowSuppressionRamp{0.35, 0.70};
inline constexpr SmoothRampBounds aeolianUnfrozenDuneTemperatureRamp{273.5, 282.0};
inline constexpr SmoothRampBounds aeolianSubaerialRamp{0.5, 4.0};
inline constexpr SmoothRampBounds aeolianDuneActivationRamp{0.18, 0.52};
inline constexpr SmoothRampBounds aeolianYardangActivationRamp{0.22, 0.58};
inline constexpr SmoothRampBounds aeolianErgPatchNoiseRamp{0.02, 0.28};
inline constexpr SmoothRampBounds aeolianSandSeaSaturationRamp{0.72, 0.90};
inline constexpr double aeolianSandSeaMaximumSaturationBlend = 0.70;

inline constexpr double planformCoarseWavelengthMeters = 2'800.0;
inline constexpr double planformMediumWavelengthMeters = 720.0;
inline constexpr double planformFineWavelengthMeters = 180.0;
inline constexpr double planformWarpMeters = 420.0;
inline constexpr double planformBaseAmplitudeMeters = 14.0;
inline constexpr double planformSteepBonusMeters = 6.0;

inline constexpr double cliffWaveWeight = 0.55;
inline constexpr double cliffSlopeWeight = 0.55;
inline constexpr double cliffHeadlandWeight = 0.25;
inline constexpr double shorePlatformDatumMeters = 0.35;
inline constexpr double shorePlatformFlattenStrength = 0.72;
inline constexpr double seaCliffBaseHeightMeters = 8.5;
inline constexpr double seaCliffWaveBonusMeters = 7.5;
inline constexpr double seaCliffCragAmplitudeMeters = 2.8;
inline constexpr double seaCliffButtressWavelengthMeters = 55.0;
inline constexpr double seaCliffButtressAmplitudeMeters = 4.0;
inline constexpr double seaCliffFractureWavelengthMeters = 36.0;
inline constexpr double seaCliffFractureAmplitudeMeters = 1.1;
inline constexpr double seaCliffMajorStrataWavelengthMeters = 11.0;
inline constexpr double seaCliffMinorStrataWavelengthMeters = 4.5;
inline constexpr double seaCliffMajorStrataRadiansPerMeter =
    6.283185307179586476925286766559 / seaCliffMajorStrataWavelengthMeters;
inline constexpr double seaCliffMinorStrataRadiansPerMeter =
    6.283185307179586476925286766559 / seaCliffMinorStrataWavelengthMeters;
inline constexpr double seaCliffMajorStrataAmplitudeMeters = 0.60;
inline constexpr double seaCliffMinorStrataAmplitudeMeters = 0.18;
inline constexpr double seaCliffStrataDipMeters = 2.8;

// Dean (1991) equilibrium sandy shoreface h(x) = -A * x^(2/3) with A = 0.10 m^(1/3) for 0.25 mm medium sand and
// regularized swash-zone foreshore offset x_0 = 2.0 m (x_0^(2/3) = cbrt(4) = 1.5874010519681994).
inline constexpr double deanSandProfileScaleMetersOneThird = 0.10;
inline constexpr double deanForeshoreOffsetMeters = 2.0;
inline constexpr double deanForeshoreOffsetTwoThirdsPower = 1.5874010519681994;
inline constexpr double deanShelfMinimumSlope = 0.035;
inline constexpr double deanShelfMaximumSlope = 0.18;
inline constexpr double beachBermBaseHeightMeters = 1.45;
inline constexpr double beachBermWaveBonusMeters = 0.55;
inline constexpr double beachBermForeduneMeters = 0.50;

// Wind-sculpted aeolian dunes and yardangs (Bagnold 1941; Andreotti, Claudin & Douady 2002; Claudin & Andreotti 2006).
inline constexpr double duneMinimumWavelengthMeters = 22.0;
inline constexpr double duneMaximumWavelengthMeters = 240.0;
inline constexpr double dunePhasorRegularizationSquared = 0.09;
inline constexpr double aeolianErgEnvelopeWavelengthMeters = 14'000.0;
inline constexpr double aeolianErgAlongWindOffsetMeters = 4'200.0;
inline constexpr double yardangCrossWindWavelengthMeters = 45.0;
inline constexpr double yardangMinimumAmplitudeMeters = 1.5;
inline constexpr double yardangAdditionalAmplitudeMeters = 6.0;
inline constexpr std::array<double, 4U> yardangAlongWindOffsetsMeters{-54.0, -18.0, 18.0, 54.0};
inline constexpr std::array<double, 4U> yardangAlongWindWeights{0.20, 0.30, 0.30, 0.20};

// Amplitude slope factors keep combined peak-warp leeward slip-face slopes strictly below the 34 deg dry-sand Coulomb
// angle of repose across all planetary aerodynamic drag lengths.
inline constexpr std::array<AeolianDuneScaleParameters, 2U> aeolianDuneScaleCascade{{
    {1.0, 950.0, 0.48, 0.044, 6.0, 1.0, 180.0, 1.25, 0x4A9C2E71B8350F63ULL, 0x2F85C194E37B6A0DULL},
    {6.5, 10'000.0, 0.36, 0.015, 11.0, 1.25, 900.0, 0.70, 0x8D31F6B40E7A529DULL, 0xB742E8059C1D3F6BULL},
}};

// Pure consteval 16-angle unit circle phasors (cos(k*pi/8), sin(k*pi/8)) in .rodata for branch-free corner lookup.
namespace detail {

[[nodiscard]] consteval std::array<std::array<double, 2U>, 16U> generateDuneCornerUnitPhasors() noexcept {
    const auto phasors = branchlessMath::generateUnitCirclePhasorTable<16U>();
    std::array<std::array<double, 2U>, 16U> table{};
    for (std::size_t angleIndex = 0U; angleIndex < 16U; ++angleIndex) {
        table[angleIndex] = {phasors[angleIndex].cosineValue, phasors[angleIndex].sineValue};
    }
    return table;
}

[[nodiscard]] consteval bool verifyDuneCornerUnitPhasors(
    const std::array<std::array<double, 2U>, 16U>& phasors) noexcept {
    for (const auto& phasor : phasors) {
        const double squaredNorm = phasor[0U] * phasor[0U] + phasor[1U] * phasor[1U];
        if (branchlessMath::constevalAbsoluteDouble(squaredNorm - 1.0) > 1.0e-14) {
            return false;
        }
    }
    return phasors[0U][0U] == 1.0 && phasors[0U][1U] == 0.0 && phasors[4U][0U] == 0.0 && phasors[4U][1U] == 1.0 &&
           phasors[8U][0U] == -1.0 && phasors[8U][1U] == 0.0 && phasors[12U][0U] == 0.0 && phasors[12U][1U] == -1.0;
}

} // namespace detail

inline constexpr std::array<std::array<double, 2U>, 16U> duneCornerUnitPhasors =
    detail::generateDuneCornerUnitPhasors();
static_assert(detail::verifyDuneCornerUnitPhasors(duneCornerUnitPhasors));

// Zero-mean 16-entry Perlin (2002) cube-edge gradient directions (uniform norm sqrt(2), scaled by 1/sqrt(2) at exit).
inline constexpr std::array<std::array<double, 3U>, 16U> perlinEdgeGradientTable{{
    {1.0, 1.0, 0.0},
    {-1.0, 1.0, 0.0},
    {1.0, -1.0, 0.0},
    {-1.0, -1.0, 0.0},
    {1.0, 0.0, 1.0},
    {-1.0, 0.0, 1.0},
    {1.0, 0.0, -1.0},
    {-1.0, 0.0, -1.0},
    {0.0, 1.0, 1.0},
    {0.0, -1.0, 1.0},
    {0.0, 1.0, -1.0},
    {0.0, -1.0, -1.0},
    {1.0, 1.0, 0.0},
    {-1.0, -1.0, 0.0},
    {1.0, 0.0, 1.0},
    {-1.0, 0.0, -1.0},
}};

// Deterministic 64-bit domain-separation salts for world-fixed coastal and aeolian noise fields.
inline constexpr std::uint64_t planformWarpFirstSalt = 0x51C3A7E91204B8D1ULL;
inline constexpr std::uint64_t planformCoarseSalt = 0x3B7D19E4C250F6A9ULL;
inline constexpr std::uint64_t planformMediumSalt = 0x7E4A82C1D9035B17ULL;
inline constexpr std::uint64_t planformFineSalt = 0xC618F3A52E97D40BULL;
inline constexpr std::uint64_t seaCliffButtressSalt = 0x2B9F6E41C083D5A7ULL;
inline constexpr std::uint64_t seaCliffFractureSalt = 0x8C4D17A3E952F06BULL;
inline constexpr std::uint64_t yardangNoiseSalt = 0xE19A53C7406D8B25ULL;
inline constexpr std::uint64_t aeolianErgEnvelopeSeedSalt = 0x6F2A8C14D905E3B7ULL;
inline constexpr std::uint64_t coastalAeolianDefaultSeed = 0x434F41535441454FULL;

} // namespace derivean::engine::surfaceExplorer
