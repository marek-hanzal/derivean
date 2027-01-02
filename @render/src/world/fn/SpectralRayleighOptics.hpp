// Eight-band [380, 740] nm CIE 1931 / ISO 11664-2 D65 spectral radiative-transfer primitives (Rayleigh, Mie,
// stratospheric Chappuis ozone, Planck blackbody, and Pope & Fry / Morel water optics) projected through
// CIE XYZ -> linear Rec.2020 -> constant-luminance gamut-safe linear Rec.709 feeding AgX.
// References: Wyman, Sloan & Shirley (2013); ISO/CIE 11664-2:2022; ITU-R BT.2087; Sneep & Ubachs (2005);
// Burkholder & Talukdar (1994); Serdyuchenko et al. (2014); Pope & Fry (1997); Morel (1974) (docs/credits.md).
#pragma once

#include "branchless-math/fn/CompileTimeMathematics.hpp"
#include "world/constant/SpectralOpticsTables.hpp"
#include "world/fn/StratosphericOzoneSlantColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Eight contiguous CIE 1931 / D65 visible bands partitioning [380, 740] nm:
// shortWavelengthBands: 420.9, 450.5, 484.1, 524.6 nm; longWavelengthBands: 558.2, 591.8, 625.5, 663.4 nm.
struct SpectralBandEight {
    glm::dvec4 shortWavelengthBands{0.0};
    glm::dvec4 longWavelengthBands{0.0};
};

inline constexpr glm::dvec4 spectralRayleighCrossSectionShort{2.9268527, 2.2351398, 1.6736996, 1.2124483};
inline constexpr glm::dvec4 spectralRayleighCrossSectionLong{0.9456675, 0.7479757, 0.5993478, 0.4739475};

// Stratospheric Chappuis ozone 300 DU vertical optical depth (Burkholder & Talukdar 1994; Serdyuchenko et al. 2014).
inline constexpr glm::dvec4 spectralChappuisOzoneOpticalDepthShort{0.0004550, 0.0020715, 0.0067127, 0.0172982};
inline constexpr glm::dvec4 spectralChappuisOzoneOpticalDepthLong{0.0316036, 0.0386800, 0.0302999, 0.0154193};

// D65-normalized CIE 1931 XYZ -> linear Rec.2020 projection rows (exact sum == 1.0000000 per primary).
inline constexpr glm::dvec4 spectralCieRec2020RedShort{0.0138667, 0.0387994, -0.0441709, -0.0340119};
inline constexpr glm::dvec4 spectralCieRec2020RedLong{0.2029683, 0.4402210, 0.3315605, 0.0507669};
inline constexpr glm::dvec4 spectralCieRec2020GreenShort{-0.0146191, -0.0473305, 0.1120987, 0.3883077};
inline constexpr glm::dvec4 spectralCieRec2020GreenLong{0.4019754, 0.1535076, 0.0049693, 0.0010909};
inline constexpr glm::dvec4 spectralCieRec2020BlueShort{0.1267471, 0.6538020, 0.2138907, 0.0183363};
inline constexpr glm::dvec4 spectralCieRec2020BlueLong{-0.0086038, -0.0040122, -0.0001311, -0.0000289};

// Strictly non-negative Rec.709 transmittance weights (exact sum == 1.0000000 per channel).
inline constexpr glm::dvec4 spectralPositiveTransmittanceRedShort{0.0155350, 0.0309620, 0.0, 0.0};
inline constexpr glm::dvec4 spectralPositiveTransmittanceRedLong{0.0704030, 0.4449392, 0.3800965, 0.0580643};
inline constexpr glm::dvec4 spectralPositiveTransmittanceGreenShort{0.0, 0.0, 0.1162909, 0.3950109};
inline constexpr glm::dvec4 spectralPositiveTransmittanceGreenLong{0.3827274, 0.1059709, 0.0, 0.0};
inline constexpr glm::dvec4 spectralPositiveTransmittanceBlueShort{0.1291547, 0.6642071, 0.2066382, 0.0};

static_assert(engine::branchlessMath::constevalAbsoluteDouble(
                  (spectralCieRec2020RedShort.x + spectralCieRec2020RedShort.y + spectralCieRec2020RedShort.z +
                   spectralCieRec2020RedShort.w + spectralCieRec2020RedLong.x + spectralCieRec2020RedLong.y +
                   spectralCieRec2020RedLong.z + spectralCieRec2020RedLong.w) -
                  1.0) < 1.0e-6);
static_assert(engine::branchlessMath::constevalAbsoluteDouble(
                  (spectralCieRec2020GreenShort.x + spectralCieRec2020GreenShort.y + spectralCieRec2020GreenShort.z +
                   spectralCieRec2020GreenShort.w + spectralCieRec2020GreenLong.x + spectralCieRec2020GreenLong.y +
                   spectralCieRec2020GreenLong.z + spectralCieRec2020GreenLong.w) -
                  1.0) < 1.0e-6);
static_assert(engine::branchlessMath::constevalAbsoluteDouble(
                  (spectralCieRec2020BlueShort.x + spectralCieRec2020BlueShort.y + spectralCieRec2020BlueShort.z +
                   spectralCieRec2020BlueShort.w + spectralCieRec2020BlueLong.x + spectralCieRec2020BlueLong.y +
                   spectralCieRec2020BlueLong.z + spectralCieRec2020BlueLong.w) -
                  1.0) < 1.0e-6);

// Piecewise-linear wavelength interpolation across Rec.709 primary anchors (450, 535, 625 nm) for broadband spectra.
[[nodiscard]] inline SpectralBandEight interpolateRgbToSpectralBandEight(const glm::dvec3& linearRgb) noexcept {
    constexpr double weightAt484 = (484.0645 - 450.0) / 85.0;
    constexpr double weightAt525 = (524.6120 - 450.0) / 85.0;
    constexpr double weightAt558 = (558.1856 - 535.0) / 90.0;
    constexpr double weightAt592 = (591.8381 - 535.0) / 90.0;
    return SpectralBandEight{
        .shortWavelengthBands =
            {
                linearRgb.z,
                linearRgb.z,
                linearRgb.z + (linearRgb.y - linearRgb.z) * weightAt484,
                linearRgb.z + (linearRgb.y - linearRgb.z) * weightAt525,
            },
        .longWavelengthBands =
            {
                linearRgb.y + (linearRgb.x - linearRgb.y) * weightAt558,
                linearRgb.y + (linearRgb.x - linearRgb.y) * weightAt592,
                linearRgb.x,
                linearRgb.x,
            },
    };
}

// Projects 8-band spectral radiance through CIE XYZ -> linear Rec.2020 -> ITU-R BT.2087 linear Rec.709 with
// constant-luminance gamut-safe compression toward neutral luminance Y when any channel falls below 0.
[[nodiscard]] inline glm::dvec3 projectSpectralBandEightRadianceToRgb(const SpectralBandEight& bands) noexcept {
    const double redRec2020 = glm::dot(bands.shortWavelengthBands, spectralCieRec2020RedShort) +
                              glm::dot(bands.longWavelengthBands, spectralCieRec2020RedLong);
    const double greenRec2020 = glm::dot(bands.shortWavelengthBands, spectralCieRec2020GreenShort) +
                                glm::dot(bands.longWavelengthBands, spectralCieRec2020GreenLong);
    const double blueRec2020 = glm::dot(bands.shortWavelengthBands, spectralCieRec2020BlueShort) +
                               glm::dot(bands.longWavelengthBands, spectralCieRec2020BlueLong);
    glm::dvec3 linearRec709{
        1.6604910 * redRec2020 - 0.5876411 * greenRec2020 - 0.0728499 * blueRec2020,
        -0.1245505 * redRec2020 + 1.1328999 * greenRec2020 - 0.0083494 * blueRec2020,
        -0.0181508 * redRec2020 - 0.1005789 * greenRec2020 + 1.1187297 * blueRec2020,
    };
    const double luminanceY =
        std::max(0.0, 0.2126 * linearRec709.x + 0.7152 * linearRec709.y + 0.0722 * linearRec709.z);
    const double minimumChannel = std::min({linearRec709.x, linearRec709.y, linearRec709.z});
    if (minimumChannel < 0.0 && luminanceY > 1.0e-12) {
        const double compressionScale = luminanceY / (luminanceY - minimumChannel);
        linearRec709 = glm::dvec3{luminanceY} + compressionScale * (linearRec709 - glm::dvec3{luminanceY});
    }
    return glm::max(linearRec709, glm::dvec3{0.0});
}

[[nodiscard]] inline glm::dvec3 projectSpectralBandEightTransmittanceToRgb(const SpectralBandEight& bands) noexcept {
    const double red = glm::dot(bands.shortWavelengthBands, spectralPositiveTransmittanceRedShort) +
                       glm::dot(bands.longWavelengthBands, spectralPositiveTransmittanceRedLong);
    const double green = glm::dot(bands.shortWavelengthBands, spectralPositiveTransmittanceGreenShort) +
                         glm::dot(bands.longWavelengthBands, spectralPositiveTransmittanceGreenLong);
    const double blue = glm::dot(bands.shortWavelengthBands, spectralPositiveTransmittanceBlueShort);
    return glm::clamp(glm::dvec3{red, green, blue}, glm::dvec3{0.0}, glm::dvec3{1.0});
}

// Evaluates exact 8-band CIE 1931 -> Rec.2020 -> Rec.709 direct solar transmittance matching
// AtmosphericTransmittance.slang.
[[nodiscard]] inline glm::dvec3 evaluateSpectralDirectSolarTransmittanceRgb(
    double rayleighColumn, double mieColumn, double fogOpticalDepth, double rayleighOpticalDepth550Nanometers,
    const glm::dvec3& physicalMieAndAbsorptionRgb, double stratosphericOzoneColumn = 0.0) noexcept {
    const SpectralBandEight mieAndAbsorption = interpolateRgbToSpectralBandEight(physicalMieAndAbsorptionRgb);
    const double safeRayleigh = std::max(0.0, rayleighOpticalDepth550Nanometers) * std::max(0.0, rayleighColumn);
    const double safeMie = std::max(0.0, mieColumn);
    const double safeFog = std::max(0.0, fogOpticalDepth);
    const double safeOzone = std::max(0.0, stratosphericOzoneColumn);
    const glm::dvec4 opticalDepthShort = spectralRayleighCrossSectionShort * safeRayleigh +
                                         mieAndAbsorption.shortWavelengthBands * safeMie +
                                         spectralChappuisOzoneOpticalDepthShort * safeOzone + glm::dvec4{safeFog};
    const glm::dvec4 opticalDepthLong = spectralRayleighCrossSectionLong * safeRayleigh +
                                        mieAndAbsorption.longWavelengthBands * safeMie +
                                        spectralChappuisOzoneOpticalDepthLong * safeOzone + glm::dvec4{safeFog};
    const SpectralBandEight transmittance{
        .shortWavelengthBands = glm::exp(-opticalDepthShort),
        .longWavelengthBands = glm::exp(-opticalDepthLong),
    };
    return glm::clamp(projectSpectralBandEightRadianceToRgb(transmittance), glm::dvec3{0.0}, glm::dvec3{1.0});
}

// Evaluates D65-relative Planck blackbody radiance across all 8 CIE 1931 bands [380, 740] nm (1.78 linear Y at 1800 K).
inline void computePlanckBlackbodySpectralBands(double temperatureKelvin, double radiatorScale,
                                                glm::vec4& shortWavelengthBandsOut,
                                                glm::vec4& longWavelengthBandsOut) noexcept {
    constexpr double visibilityStartKelvin = 550.0;
    constexpr double visibilityFullKelvin = 650.0;
    shortWavelengthBandsOut = glm::vec4{0.0f};
    longWavelengthBandsOut = glm::vec4{0.0f};
    if (!std::isfinite(temperatureKelvin) || !(temperatureKelvin > visibilityStartKelvin) || !(radiatorScale > 0.0)) {
        return;
    }
    const double normalizedVisibility = std::clamp(
        (temperatureKelvin - visibilityStartKelvin) / (visibilityFullKelvin - visibilityStartKelvin), 0.0, 1.0);
    const double visibilityTaper = normalizedVisibility * normalizedVisibility * (3.0 - 2.0 * normalizedVisibility);
    const double combinedScale = radiatorScale * visibilityTaper;
    const double inverseTemperatureKelvin = 1.0 / temperatureKelvin;
    constexpr std::array<double, spectralBandEightCount> bandD65RelativeScales{
        10519427.1971, 5939671.1686, 4293197.9261, 3058329.8957, 2362816.2224, 1997306.8375, 1579401.6387, 1240749.3783,
    };
    std::array<float, spectralBandEightCount> bandValues{};
    for (std::size_t bandIndex = 0U; bandIndex < spectralBandEightCount; ++bandIndex) {
        const double exponent = spectralBandEightSecondRadiationRatiosKelvin[bandIndex] * inverseTemperatureKelvin;
        if (exponent < 80.0) {
            bandValues[bandIndex] =
                static_cast<float>((bandD65RelativeScales[bandIndex] / (std::exp(exponent) - 1.0)) * combinedScale);
        }
    }
    shortWavelengthBandsOut = glm::vec4{bandValues[0U], bandValues[1U], bandValues[2U], bandValues[3U]};
    longWavelengthBandsOut = glm::vec4{bandValues[4U], bandValues[5U], bandValues[6U], bandValues[7U]};
}

inline constexpr double maximumOzoneColumnDobsonUnits = 3'000.0;

// Chappuis visible ozone absorption optical depth RGB summary scaled to 300 DU Earth reference (Brasseur & Solomon
// 2005; Bruneton & Neyret 2008; docs/credits.md). Strictly zero when ozoneColumnDobsonUnits <= 0.
[[nodiscard]] inline glm::vec3 computeChappuisOzoneAbsorptionOpticalDepthRgb(double ozoneColumnDobsonUnits) noexcept {
    if (!std::isfinite(ozoneColumnDobsonUnits) || !(ozoneColumnDobsonUnits > 0.0)) {
        return glm::vec3{0.0f, 0.0f, 0.0f};
    }
    const double clampedDobsonUnits = std::clamp(ozoneColumnDobsonUnits, 0.0, maximumOzoneColumnDobsonUnits);
    const float ozoneScale = static_cast<float>(clampedDobsonUnits / 300.0);
    return glm::vec3{0.024f, 0.022f, 0.0014f} * ozoneScale;
}

} // namespace derivean::render::world
