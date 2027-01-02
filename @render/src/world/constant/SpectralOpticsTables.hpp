// Pure C++23 consteval spectral, Rayleigh/Mie scattering, and 32x32 GGX multi-scattering optical lookup tables placed
// strictly in .rodata (0 ms startup, 0 heap allocations).
// Credits: Tiesinga et al. (2021) CODATA 2018; Planck (1901); ISO/CIE 11664-2; Wyman, Sloan & Shirley (2013);
// Sneep & Ubachs (2005); Henyey & Greenstein (1941); Kulla & Conty (2017) (docs/credits.md).
#pragma once

#include "branchless-math/fn/CompileTimeMathematics.hpp"

#include <array>
#include <cstddef>
#include <numbers>

namespace derivean::render::world {

inline constexpr std::size_t spectralBandSixCount = 6U;
inline constexpr std::size_t spectralBandEightCount = 8U;
inline constexpr std::size_t opticalLookupTableSideDimension = 32U;
inline constexpr std::size_t opticalLookupTableTexelCount =
    opticalLookupTableSideDimension * opticalLookupTableSideDimension;

inline constexpr double codataSecondRadiationConstantNanometerKelvin = 1.4387768775e7;
inline constexpr double referenceRayleighWavelengthNanometers = 550.0;

// Effective centroid wavelengths [nm] for the 6 CIE 1931 / D65 visible-spectrum bands matching SpectralRayleighOptics.
inline constexpr std::array<double, spectralBandSixCount> spectralBandSixCentroidNanometers{
    444.4700, 494.6200, 536.1500, 578.4300, 615.4600, 651.8400,
};

struct SpectralOpticalBandEntry {
    double wavelengthNanometers = 550.0;
    double rayleighCrossSectionRatio550 = 1.0;
    double planckSecondRadiationRatioKelvin = 0.0;
    double cieColorMatchingWeightX = 0.0;
    double cieColorMatchingWeightY = 0.0;
    double cieColorMatchingWeightZ = 0.0;
};

namespace detail {

[[nodiscard]] consteval double evaluateCie1931GaussianLobe(double wavelengthNanometers, double peakNanometers,
                                                           double leftSlope, double rightSlope) noexcept {
    const double delta = wavelengthNanometers - peakNanometers;
    const double scaled = delta * (delta < 0.0 ? leftSlope : rightSlope);
    return engine::branchlessMath::constevalExponentialDouble(-0.5 * scaled * scaled);
}

[[nodiscard]] consteval std::array<double, spectralBandSixCount>
generateSpectralBandSixSecondRadiationRatios() noexcept {
    std::array<double, spectralBandSixCount> ratios{};
    for (std::size_t bandIndex = 0U; bandIndex < spectralBandSixCount; ++bandIndex) {
        ratios[bandIndex] = codataSecondRadiationConstantNanometerKelvin / spectralBandSixCentroidNanometers[bandIndex];
    }
    return ratios;
}

// Uniform 8-band visible spectrum over [380, 740] nm (45 nm bins; centroids 402.5..717.5 nm) using Wyman, Sloan &
// Shirley (2013) analytic CIE 1931 2-degree CMFs normalized so photopic luminance weights sum to 1.0.
[[nodiscard]] consteval std::array<SpectralOpticalBandEntry, spectralBandEightCount>
generateEightBandSpectralOpticalTable() noexcept {
    std::array<SpectralOpticalBandEntry, spectralBandEightCount> table{};
    double photopicLuminanceSum = 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < spectralBandEightCount; ++bandIndex) {
        const double wavelength = 380.0 + (static_cast<double>(bandIndex) + 0.5) * 45.0;
        const double ratio = referenceRayleighWavelengthNanometers / wavelength;
        const double squaredRatio = ratio * ratio;
        const double weightX = 1.056 * evaluateCie1931GaussianLobe(wavelength, 599.8, 0.0264, 0.0323) +
                               0.362 * evaluateCie1931GaussianLobe(wavelength, 442.0, 0.0624, 0.0374) -
                               0.065 * evaluateCie1931GaussianLobe(wavelength, 501.1, 0.0490, 0.0382);
        const double weightY = 0.821 * evaluateCie1931GaussianLobe(wavelength, 568.8, 0.0213, 0.0247) +
                               0.286 * evaluateCie1931GaussianLobe(wavelength, 530.9, 0.0613, 0.0322);
        const double weightZ = 1.217 * evaluateCie1931GaussianLobe(wavelength, 437.0, 0.0845, 0.0278) +
                               0.681 * evaluateCie1931GaussianLobe(wavelength, 459.0, 0.0385, 0.0725);
        photopicLuminanceSum += weightY;
        table[bandIndex] = SpectralOpticalBandEntry{
            .wavelengthNanometers = wavelength,
            .rayleighCrossSectionRatio550 = squaredRatio * squaredRatio,
            .planckSecondRadiationRatioKelvin = codataSecondRadiationConstantNanometerKelvin / wavelength,
            .cieColorMatchingWeightX = weightX,
            .cieColorMatchingWeightY = weightY,
            .cieColorMatchingWeightZ = weightZ,
        };
    }
    const double inversePhotopicSum = 1.0 / photopicLuminanceSum;
    for (SpectralOpticalBandEntry& entry : table) {
        entry.cieColorMatchingWeightX *= inversePhotopicSum;
        entry.cieColorMatchingWeightY *= inversePhotopicSum;
        entry.cieColorMatchingWeightZ *= inversePhotopicSum;
    }
    return table;
}

// 32x32 .rodata Henyey-Greenstein (1941) phase table across cosTheta in [-1, 1] and g in [-0.85, 0.85].
[[nodiscard]] consteval std::array<float, opticalLookupTableTexelCount>
generateHenyeyGreensteinPhaseLookupTable32x32() noexcept {
    std::array<float, opticalLookupTableTexelCount> table{};
    for (std::size_t asymmetryRow = 0U; asymmetryRow < opticalLookupTableSideDimension; ++asymmetryRow) {
        const double asymmetryFactor = -0.85 + 1.70 * static_cast<double>(asymmetryRow) /
                                                   static_cast<double>(opticalLookupTableSideDimension - 1U);
        const double numerator = 1.0 - asymmetryFactor * asymmetryFactor;
        const double onePlusAsymmetrySquared = 1.0 + asymmetryFactor * asymmetryFactor;
        for (std::size_t cosineColumn = 0U; cosineColumn < opticalLookupTableSideDimension; ++cosineColumn) {
            const double cosineTheta = -1.0 + 2.0 * static_cast<double>(cosineColumn) /
                                                  static_cast<double>(opticalLookupTableSideDimension - 1U);
            const double denominatorBase = onePlusAsymmetrySquared - 2.0 * asymmetryFactor * cosineTheta;
            const double denominatorRoot = engine::branchlessMath::constevalSquareRootDouble(denominatorBase);
            table[asymmetryRow * opticalLookupTableSideDimension + cosineColumn] =
                static_cast<float>(numerator / (4.0 * std::numbers::pi * denominatorBase * denominatorRoot));
        }
    }
    return table;
}

[[nodiscard]] consteval double evaluateSmithGgxLambda(double cosineAngle, double alphaSquared) noexcept {
    const double cosineSquared = cosineAngle * cosineAngle;
    const double tangentSquared = (1.0 - cosineSquared) / cosineSquared;
    return 0.5 * (-1.0 + engine::branchlessMath::constevalSquareRootDouble(1.0 + alphaSquared * tangentSquared));
}

// 32x32 .rodata GGX multi-scattering directional albedo E(mu, roughness) via 6-point Gauss-Legendre theta quadrature
// paired with 6-point azimuthal midpoint quadrature over [0, pi] (Kulla & Conty 2017, docs/credits.md).
[[nodiscard]] consteval std::array<float, opticalLookupTableTexelCount>
generateGgxDirectionalAlbedoLookupTable32x32() noexcept {
    constexpr std::size_t thetaStrata = 6U;
    constexpr std::size_t azimuthStrata = 6U;
    // Standard 6-point Gauss-Legendre nodes and weights mapped linearly onto [0, 1].
    constexpr std::array<double, thetaStrata> gaussNodes{
        0.033765242898423986, 0.16939530676686774, 0.38069040695840155,
        0.6193095930415985,   0.8306046932331323,  0.9662347571015760,
    };
    constexpr std::array<double, thetaStrata> gaussWeights{
        0.08566224618958517, 0.1803807865240693, 0.23395696728634552,
        0.23395696728634552, 0.1803807865240693, 0.08566224618958517,
    };

    std::array<double, azimuthStrata> azimuthCosines{};
    for (std::size_t azimuthIndex = 0U; azimuthIndex < azimuthStrata; ++azimuthIndex) {
        const double azimuthRadians =
            std::numbers::pi * (static_cast<double>(azimuthIndex) + 0.5) / static_cast<double>(azimuthStrata);
        azimuthCosines[azimuthIndex] = engine::branchlessMath::constevalCosineSineDouble(azimuthRadians).cosineValue;
    }

    std::array<double, opticalLookupTableSideDimension> viewCosines{};
    std::array<double, opticalLookupTableSideDimension> viewSines{};
    for (std::size_t cosineColumn = 0U; cosineColumn < opticalLookupTableSideDimension; ++cosineColumn) {
        const double cosineView =
            (static_cast<double>(cosineColumn) + 0.5) / static_cast<double>(opticalLookupTableSideDimension);
        viewCosines[cosineColumn] = cosineView;
        viewSines[cosineColumn] = engine::branchlessMath::constevalSquareRootDouble(1.0 - cosineView * cosineView);
    }

    std::array<float, opticalLookupTableTexelCount> table{};
    constexpr double inverseAzimuthStrata = 1.0 / static_cast<double>(azimuthStrata);
    for (std::size_t roughnessRow = 0U; roughnessRow < opticalLookupTableSideDimension; ++roughnessRow) {
        const double perceptualRoughness =
            (static_cast<double>(roughnessRow) + 0.5) / static_cast<double>(opticalLookupTableSideDimension);
        const double alpha = perceptualRoughness * perceptualRoughness;
        const double alphaSquared = alpha * alpha;
        std::array<double, thetaStrata> halfCosines{};
        std::array<double, thetaStrata> halfSines{};
        for (std::size_t thetaIndex = 0U; thetaIndex < thetaStrata; ++thetaIndex) {
            const double uniformTheta = gaussNodes[thetaIndex];
            const double cosineHalfSquared = (1.0 - uniformTheta) / (1.0 + (alphaSquared - 1.0) * uniformTheta);
            halfCosines[thetaIndex] = engine::branchlessMath::constevalSquareRootDouble(cosineHalfSquared);
            halfSines[thetaIndex] = engine::branchlessMath::constevalSquareRootDouble(1.0 - cosineHalfSquared);
        }

        for (std::size_t cosineColumn = 0U; cosineColumn < opticalLookupTableSideDimension; ++cosineColumn) {
            const double cosineView = viewCosines[cosineColumn];
            const double sineView = viewSines[cosineColumn];
            const double lambdaView = evaluateSmithGgxLambda(cosineView, alphaSquared);
            double albedoSum = 0.0;
            for (std::size_t thetaIndex = 0U; thetaIndex < thetaStrata; ++thetaIndex) {
                const double cosineHalf = halfCosines[thetaIndex];
                const double sineHalf = halfSines[thetaIndex];
                const double sampleScale =
                    (gaussWeights[thetaIndex] * inverseAzimuthStrata) / (cosineView * cosineHalf);
                for (std::size_t azimuthIndex = 0U; azimuthIndex < azimuthStrata; ++azimuthIndex) {
                    const double viewDotHalf =
                        sineView * sineHalf * azimuthCosines[azimuthIndex] + cosineView * cosineHalf;
                    if (viewDotHalf <= 0.0) {
                        continue;
                    }
                    const double cosineLight = 2.0 * viewDotHalf * cosineHalf - cosineView;
                    if (cosineLight <= 0.0) {
                        continue;
                    }
                    const double lambdaLight = evaluateSmithGgxLambda(cosineLight, alphaSquared);
                    albedoSum += (viewDotHalf * sampleScale) / (1.0 + lambdaView + lambdaLight);
                }
            }
            const double clampedAlbedo = albedoSum > 1.0 ? 1.0 : (albedoSum < 0.0 ? 0.0 : albedoSum);
            table[roughnessRow * opticalLookupTableSideDimension + cosineColumn] = static_cast<float>(clampedAlbedo);
        }
    }
    return table;
}

[[nodiscard]] consteval bool verifySpectralOpticalTables(
    const std::array<SpectralOpticalBandEntry, spectralBandEightCount>& eightBandTable,
    const std::array<float, opticalLookupTableTexelCount>& phaseTable,
    const std::array<float, opticalLookupTableTexelCount>& ggxAlbedoTable) noexcept {
    double photopicSum = 0.0;
    for (std::size_t bandIndex = 0U; bandIndex < spectralBandEightCount; ++bandIndex) {
        if (!(eightBandTable[bandIndex].rayleighCrossSectionRatio550 > 0.0) ||
            !(eightBandTable[bandIndex].planckSecondRadiationRatioKelvin > 0.0)) {
            return false;
        }
        if (bandIndex > 0U && eightBandTable[bandIndex].rayleighCrossSectionRatio550 >=
                                  eightBandTable[bandIndex - 1U].rayleighCrossSectionRatio550) {
            return false;
        }
        photopicSum += eightBandTable[bandIndex].cieColorMatchingWeightY;
    }
    if (engine::branchlessMath::constevalAbsoluteDouble(photopicSum - 1.0) > 1.0e-12) {
        return false;
    }
    const std::size_t forwardRowOffset = (opticalLookupTableSideDimension - 1U) * opticalLookupTableSideDimension;
    if (!(phaseTable[forwardRowOffset + opticalLookupTableSideDimension - 1U] > phaseTable[forwardRowOffset])) {
        return false;
    }
    for (const float albedoValue : ggxAlbedoTable) {
        if (!(albedoValue > 0.0f && albedoValue <= 1.0f)) {
            return false;
        }
    }
    return ggxAlbedoTable[opticalLookupTableSideDimension - 1U] > 0.99f;
}

} // namespace detail

inline constexpr std::array<double, spectralBandSixCount> spectralBandSixSecondRadiationRatiosKelvin =
    detail::generateSpectralBandSixSecondRadiationRatios();

inline constexpr std::array<SpectralOpticalBandEntry, spectralBandEightCount> eightBandSpectralOpticalTable =
    detail::generateEightBandSpectralOpticalTable();

inline constexpr std::array<float, opticalLookupTableTexelCount> henyeyGreensteinPhaseLookupTable32x32 =
    detail::generateHenyeyGreensteinPhaseLookupTable32x32();

inline constexpr std::array<float, opticalLookupTableTexelCount> ggxDirectionalAlbedoLookupTable32x32 =
    detail::generateGgxDirectionalAlbedoLookupTable32x32();

static_assert(detail::verifySpectralOpticalTables(eightBandSpectralOpticalTable, henyeyGreensteinPhaseLookupTable32x32,
                                                  ggxDirectionalAlbedoLookupTable32x32));

} // namespace derivean::render::world
