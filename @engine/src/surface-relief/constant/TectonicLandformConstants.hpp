#pragma once

#include "surface-relief/constant/TectonicRockCragConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Physical constants, multiscale wavelengths, and zero-mean amplitude envelopes for continuous tectonic mountain,
// fold-and-thrust wedge, extensional rift horst-and-graben, brittle fault-scarp, and continental shield relief
// (Davis, Suppe & Dahlen 1983; Dahlen 1984; Buck 1991; Scholz 2002; Anderson 1951; Perlin 2002; docs/credits.md).

struct TectonicRampBounds {
    double lowerBound = 0.0;
    double upperBound = 1.0;
    double inverseSpan = 1.0;
};

[[nodiscard]] consteval TectonicRampBounds makeTectonicRampBounds(double lowerBound, double upperBound) noexcept {
    return {lowerBound, upperBound, 1.0 / (upperBound - lowerBound)};
}

[[nodiscard]] constexpr double clampTectonicUnit(double value) noexcept {
    return value < 0.0 ? 0.0 : (value > 1.0 ? 1.0 : value);
}

[[nodiscard]] constexpr double evaluateTectonicRamp(TectonicRampBounds bounds, double value) noexcept {
    const double clamped = clampTectonicUnit((value - bounds.lowerBound) * bounds.inverseSpan);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

struct TectonicRampValueAndSlope {
    double value = 0.0;
    double slope = 0.0;
};

[[nodiscard]] constexpr TectonicRampValueAndSlope evaluateTectonicRampWithSlope(TectonicRampBounds bounds,
                                                                                double value) noexcept {
    const double normalized = (value - bounds.lowerBound) * bounds.inverseSpan;
    if (normalized <= 0.0) {
        return {0.0, 0.0};
    }
    if (normalized >= 1.0) {
        return {1.0, 0.0};
    }
    return {normalized * normalized * (3.0 - 2.0 * normalized),
            6.0 * normalized * (1.0 - normalized) * bounds.inverseSpan};
}

struct TectonicOrogenOctaveDescriptor {
    double wavelengthMeters = 1'000.0;
    double inverseWavelengthMeters = 1.0 / 1'000.0;
    double amplitudeMeters = 100.0;
    double polarityWarpRatio = 0.0;
    double modulationBase = 1.0;
    double modulationGain = 0.0;
    std::uint64_t seedSalt = 0U;
};

struct TectonicSteppedScarpDescriptor {
    double primaryWavelengthMeters = 6'000.0;
    double primaryInverseWavelengthMeters = 1.0 / 6'000.0;
    double secondaryWavelengthMeters = 1'800.0;
    double secondaryInverseWavelengthMeters = 1.0 / 1'800.0;
    double primaryAmplitudeMeters = 130.0;
    double secondaryAmplitudeMeters = 24.0;
    double primaryStepSteepness = 3.8;
    double primaryTiltSlope = 0.22;
    double secondaryStepSteepness = 3.2;
    double secondaryWarpRatio = 0.25;
    double secondaryRidgeWeight = 0.0;
    double secondaryActivityWeight = 0.75;
    std::uint64_t primarySeedSalt = 0U;
    std::uint64_t secondarySeedSalt = 0U;
    bool useFourTapPrimaryStrike = true;
};

inline constexpr std::uint64_t tectonicDefaultSeedSalt = 0x544543544F4E4943ULL;
inline constexpr double tectonicMinimumPlanetRadiusMeters = 10'000.0;
inline constexpr double tectonicPerlinNormalizationGain = 2.0;
inline constexpr double tectonicInverseSquareRootTwo = 0.70710678118654752440;
inline constexpr double tectonicInverseSquareRootThree = 0.57735026918962576451;
inline constexpr double tectonicStrikeInnerOffsetRatio = 0.40;
inline constexpr double tectonicStrikeOuterOffsetRatio = 1.10;
inline constexpr double tectonicStrikeInnerTapWeight = 0.30;
inline constexpr double tectonicStrikeOuterTapWeight = 0.20;
inline constexpr double tectonicStrikeFullCoherenceGain = 1.9611613513818404; // 1 / sqrt(2 * 0.30^2 + 2 * 0.20^2)
inline constexpr double tectonicMacroSlopeRegularization = 0.008;
inline constexpr double tectonicMacroSlopeRegularizationSquared =
    tectonicMacroSlopeRegularization * tectonicMacroSlopeRegularization;
inline constexpr double tectonicSubmergedBaseAmplitudeFraction = 0.24;
inline constexpr double tectonicCoastalPlainMinimumShieldFactor = 0.22;

// Sixteen zero-mean isotropic unit-length cube-edge and regular-tetrahedron Perlin (2002) lattice gradients packed as
// 32-byte-aligned 4-double vectors (x, y, z, 0) for branchless SIMD corner loads.
alignas(32) inline constexpr std::array<std::array<double, 4U>, 16U> tectonicPerlinGradientTable{{
    {tectonicInverseSquareRootTwo, tectonicInverseSquareRootTwo, 0.0, 0.0},
    {-tectonicInverseSquareRootTwo, tectonicInverseSquareRootTwo, 0.0, 0.0},
    {tectonicInverseSquareRootTwo, -tectonicInverseSquareRootTwo, 0.0, 0.0},
    {-tectonicInverseSquareRootTwo, -tectonicInverseSquareRootTwo, 0.0, 0.0},
    {tectonicInverseSquareRootTwo, 0.0, tectonicInverseSquareRootTwo, 0.0},
    {-tectonicInverseSquareRootTwo, 0.0, tectonicInverseSquareRootTwo, 0.0},
    {tectonicInverseSquareRootTwo, 0.0, -tectonicInverseSquareRootTwo, 0.0},
    {-tectonicInverseSquareRootTwo, 0.0, -tectonicInverseSquareRootTwo, 0.0},
    {0.0, tectonicInverseSquareRootTwo, tectonicInverseSquareRootTwo, 0.0},
    {0.0, -tectonicInverseSquareRootTwo, tectonicInverseSquareRootTwo, 0.0},
    {0.0, tectonicInverseSquareRootTwo, -tectonicInverseSquareRootTwo, 0.0},
    {0.0, -tectonicInverseSquareRootTwo, -tectonicInverseSquareRootTwo, 0.0},
    {tectonicInverseSquareRootThree, tectonicInverseSquareRootThree, tectonicInverseSquareRootThree, 0.0},
    {-tectonicInverseSquareRootThree, tectonicInverseSquareRootThree, -tectonicInverseSquareRootThree, 0.0},
    {tectonicInverseSquareRootThree, -tectonicInverseSquareRootThree, -tectonicInverseSquareRootThree, 0.0},
    {-tectonicInverseSquareRootThree, -tectonicInverseSquareRootThree, tectonicInverseSquareRootThree, 0.0},
}};

// Solid-crust thermal, melt, bathymetric, regime, coherence, and bedrock-exposure smoothstep ramps.
inline constexpr TectonicRampBounds tectonicMoltenTemperatureKelvin = makeTectonicRampBounds(950.0, 1'100.0);
inline constexpr TectonicRampBounds tectonicMoltenLiquidFraction = makeTectonicRampBounds(0.01, 0.05);
inline constexpr TectonicRampBounds tectonicSubmergedElevationMeters = makeTectonicRampBounds(-500.0, -40.0);
inline constexpr TectonicRampBounds tectonicSubaerialElevationMeters = makeTectonicRampBounds(-60.0, 40.0);
inline constexpr TectonicRampBounds tectonicShieldSubaerialElevationMeters = makeTectonicRampBounds(-25.0, 35.0);
inline constexpr TectonicRampBounds tectonicCoastalPlainElevationMeters = makeTectonicRampBounds(5.0, 65.0);
inline constexpr TectonicRampBounds tectonicStrikeCoherenceBounds = makeTectonicRampBounds(0.05, 0.95);
inline constexpr TectonicRampBounds tectonicOrogenCrustalThicknessMeters = makeTectonicRampBounds(28'000.0, 44'000.0);
inline constexpr TectonicRampBounds tectonicOrogenHighlandElevationMeters = makeTectonicRampBounds(1'400.0, 3'400.0);
inline constexpr TectonicRampBounds tectonicOrogenThickenedElevationMeters = makeTectonicRampBounds(1'000.0, 2'200.0);
inline constexpr TectonicRampBounds tectonicAlpineCordilleraElevationMeters = makeTectonicRampBounds(2'760.0, 3'160.0);
inline constexpr TectonicRampBounds tectonicOrogenConvergencePerSecond = makeTectonicRampBounds(5.0e-17, 1.5e-15);
inline constexpr TectonicRampBounds tectonicOrogenMacroSlopeGradient = makeTectonicRampBounds(0.0035, 0.0140);
inline constexpr TectonicRampBounds tectonicHighlandOrogenSlopeGradient = makeTectonicRampBounds(0.0035, 0.0070);
inline constexpr TectonicRampBounds tectonicConvexMassifLaplacianPerMeter = makeTectonicRampBounds(3.0e-9, 2.5e-8);
inline constexpr TectonicRampBounds tectonicConcaveBasinLaplacianPerMeter = makeTectonicRampBounds(2.5e-9, 1.8e-8);
inline constexpr TectonicRampBounds tectonicRockyShieldElevationMeters = makeTectonicRampBounds(120.0, 400.0);
inline constexpr TectonicRampBounds tectonicPlayaSuppressionBounds = makeTectonicRampBounds(0.15, 0.55);
inline constexpr TectonicRampBounds tectonicShieldSandBurialBounds = makeTectonicRampBounds(0.25, 0.65);
inline constexpr TectonicRampBounds tectonicOrogenDamageBounds = makeTectonicRampBounds(0.22, 0.72);
inline constexpr TectonicRampBounds tectonicGlacierSharpeningFraction = makeTectonicRampBounds(0.15, 0.75);
inline constexpr TectonicRampBounds tectonicExtensionRatePerSecond = makeTectonicRampBounds(5.0e-17, 2.0e-15);
inline constexpr TectonicRampBounds tectonicExtensionDamageBounds = makeTectonicRampBounds(0.15, 0.70);
inline constexpr TectonicRampBounds tectonicFaultDamageBounds = makeTectonicRampBounds(0.30, 0.85);
inline constexpr TectonicRampBounds tectonicShearRatePerSecond = makeTectonicRampBounds(8.0e-17, 2.0e-15);
inline constexpr TectonicRampBounds tectonicCragOrogenGateBounds = makeTectonicRampBounds(0.30, 0.72);
inline constexpr TectonicRampBounds tectonicCragFaultGateBounds = makeTectonicRampBounds(0.30, 0.85);
inline constexpr TectonicRampBounds tectonicSteepFaceSlopeBounds = makeTectonicRampBounds(0.28, 0.95);
inline constexpr TectonicRampBounds tectonicCrestActivityBounds = makeTectonicRampBounds(0.45, 0.78);
inline constexpr TectonicRampBounds tectonicCrestSlopeGateBounds = makeTectonicRampBounds(0.14, 0.40);
inline constexpr TectonicRampBounds tectonicFlankLowerSlopeBounds = makeTectonicRampBounds(0.22, 0.58);
inline constexpr TectonicRampBounds tectonicFlankUpperSlopeBounds = makeTectonicRampBounds(0.95, 1.65);
inline constexpr TectonicRampBounds tectonicLowerApronElevationMeters = makeTectonicRampBounds(-80.0, 60.0);
inline constexpr TectonicRampBounds tectonicDamageBrecciaBounds = makeTectonicRampBounds(0.20, 0.75);

// Four-octave orogenic fold-and-thrust ridge descriptors with macro massif clustering (Davis, Suppe & Dahlen 1983;
// Dahlen 1984; Perlin 2002; docs/credits.md).
inline constexpr double tectonicMassifEnvelopeWavelengthMeters = 36'000.0;
inline constexpr double tectonicMassifEnvelopeInverseWavelengthMeters = 1.0 / tectonicMassifEnvelopeWavelengthMeters;
inline constexpr TectonicRampBounds tectonicMassifEnvelopeBounds = makeTectonicRampBounds(-0.22, 0.26);
inline constexpr std::uint64_t tectonicMassifEnvelopeSeedSalt = 0x4E81C63A9F05B217ULL;
// Biot (1961) crustal-thickness fold wavelength modulation & 185 km regional geological-province amplitude envelope.
inline constexpr TectonicRampBounds tectonicBiotCrustalThicknessMeters = makeTectonicRampBounds(22'000.0, 58'000.0);
inline constexpr double tectonicBiotWavelengthBaseScale = 0.72;
inline constexpr double tectonicBiotWavelengthSpanScale = 0.65;
inline constexpr double tectonicProvinceModulationWavelengthMeters = 180'000.0;
inline constexpr double tectonicProvinceModulationInverseWavelengthMeters =
    1.0 / tectonicProvinceModulationWavelengthMeters;
inline constexpr TectonicRampBounds tectonicProvinceModulationNoiseBounds = makeTectonicRampBounds(-0.65, 0.65);
inline constexpr double tectonicProvinceAmplitudeMinimumScale = 0.76;
inline constexpr double tectonicProvinceAmplitudeSpanScale = 0.48;
inline constexpr std::uint64_t tectonicProvinceModulationSeedSalt = 0x3A91C5E74D28F61BULL;
inline constexpr std::array<TectonicOrogenOctaveDescriptor, 4U> tectonicOrogenOctaves{{
    {16'000.0, 1.0 / 16'000.0, 780.0, 0.0, 1.0, 0.0, 0xA1E37C95B4D20111ULL},
    {4'600.0, 1.0 / 4'600.0, 425.0, 0.28, 0.10, 0.90, 0xC748F1029E3B6222ULL},
    {1'350.0, 1.0 / 1'350.0, 235.0, 0.24, 0.05, 0.95, 0x5B92D6E4108A4333ULL},
    {340.0, 1.0 / 340.0, 118.0, 0.18, 0.0, 1.0, 0xE3107A8C5F29D444ULL},
}};
inline constexpr double tectonicOrogenBaseRidgeSharpness = 9.0;
inline constexpr double tectonicOrogenGlacierSharpnessBoost = 9.0;
inline constexpr double tectonicRidgeCreaseFloor = 0.09;
inline constexpr double tectonicRidgeCreaseFloorSquared = tectonicRidgeCreaseFloor * tectonicRidgeCreaseFloor;
inline constexpr double tectonicRidgeAngularWeight = 0.72;
inline constexpr double tectonicRidgeExponentialScale = 0.76;
inline constexpr double tectonicOrogenBaseMeanMeters = 445.0;
inline constexpr double tectonicOrogenGlacierMeanShiftMeters = 98.0;
inline constexpr double tectonicOrogenSubaerialMeanShiftMeters = 12.0;
inline constexpr double tectonicFaultShearRidgeSharpness = 10.0;
inline constexpr double tectonicFaultShearRidgeMean = 0.540;
inline constexpr TectonicRampBounds tectonicSecondaryCragMaskBounds =
    makeTectonicRampBounds(tectonicSecondaryCragMaskLowerBound, tectonicSecondaryCragMaskUpperBound);
inline constexpr TectonicRampBounds tectonicRockyShieldCragDamageBounds =
    makeTectonicRampBounds(tectonicRockyShieldCragDamageLowerBound, tectonicRockyShieldCragDamageUpperBound);
inline constexpr TectonicRampBounds tectonicRockyShieldCragSlopeBounds =
    makeTectonicRampBounds(tectonicRockyShieldCragSlopeLowerBound, tectonicRockyShieldCragSlopeUpperBound);

// Two-scale stepped tectonic scarp descriptors for extensional rifts (Buck 1991) and active brittle faults (Scholz
// 2002).
inline constexpr TectonicSteppedScarpDescriptor tectonicRiftScarpDescriptor{
    6'000.0,
    1.0 / 6'000.0,
    1'800.0,
    1.0 / 1'800.0,
    130.0,
    24.0,
    3.8,
    0.08,
    3.2,
    0.25,
    0.0,
    0.75,
    0x3F82B7C149A5E555ULL,
    0x8D4E21A97C63B666ULL,
};
inline constexpr TectonicSteppedScarpDescriptor tectonicFaultScarpDescriptor{
    2'400.0,
    1.0 / 2'400.0,
    550.0,
    1.0 / 550.0,
    124.0,
    38.0,
    6.2,
    0.06,
    4.8,
    0.28,
    0.35,
    0.70,
    0x62C9E504B187D777ULL,
    0x94A173DE285FB888ULL,
    false,
};

// Broad continental plain/craton swells (octaves 0-1) plus exposed rocky-shield micro-relief (octaves 2-3).
inline constexpr std::array<double, 4U> tectonicShieldInverseWavelengthsMeters{
    1.0 / 9'000.0,
    1.0 / 2'800.0,
    1.0 / 480.0,
    1.0 / 110.0,
};
inline constexpr std::array<double, 4U> tectonicShieldAmplitudesMeters{8.0, 2.6, 0.75, 0.22};
inline constexpr std::array<std::uint64_t, 4U> tectonicShieldSeedSalts{
    0x1D74C8A360F29999ULL,
    0x7E3B5912C48A0AAAULL,
    0xB62094E7D13C5BBBULL,
    0x49F8A2C60E71DCCCULL,
};

} // namespace derivean::engine::surfaceExplorer
