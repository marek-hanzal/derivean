#pragma once

#include "branchless-math/fn/CompileTimeMathematics.hpp"
#include "world/constant/SpectralOpticsTables.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Six contiguous CIE 1931 / ISO 11664-2 D65 visible-spectrum bands partitioning the full [380, 780] nm range
// ([380,470], [470,518], [518,558], [558,598], [598,638], [638,780] nm; effective centroids 444.5, 494.6, 536.2 nm
// in shortWavelengthBands and 578.4, 615.5, 651.8 nm in longWavelengthBands), weighted by CIE 1931 2-degree color
// matching functions (Wyman, Sloan & Shirley 2013) and ISO/CIE 11664-2 Standard Illuminant D65 (docs/credits.md).
// Eliminates 3-channel RGB (680/550/440 nm) Rayleigh spectral aliasing in optically thick atmospheres (50-250 bar).
struct SpectralBandSix {
    glm::dvec3 shortWavelengthBands{0.0};
    glm::dvec3 longWavelengthBands{0.0};
};

// D65 x CIE-CMF bin-weighted molecular Rayleigh cross-section ratio <(550 nm / lambda)^4> per spectral band.
inline constexpr glm::dvec3 spectralRayleighCrossSectionShort{2.3727952, 1.5419811, 1.1121534};
inline constexpr glm::dvec3 spectralRayleighCrossSectionLong{0.8205599, 0.6398260, 0.5086232};

// D65-normalized CIE 1931 XYZ -> linear Rec.709 (sRGB) projection rows (each row sums to exact 1.0000000).
inline constexpr glm::dvec3 spectralCieRec709RedShort{0.0679897, -0.2586605, -0.2140284};
inline constexpr glm::dvec3 spectralCieRec709RedLong{0.5094248, 0.7111956, 0.1840788};
inline constexpr glm::dvec3 spectralCieRec709GreenShort{-0.0834015, 0.2540822, 0.5685123};
inline constexpr glm::dvec3 spectralCieRec709GreenLong{0.2922533, -0.0171128, -0.0143335};
inline constexpr glm::dvec3 spectralCieRec709BlueShort{0.8712185, 0.2426587, -0.0529896};
inline constexpr glm::dvec3 spectralCieRec709BlueLong{-0.0466504, -0.0122978, -0.0019394};

static_assert(engine::branchlessMath::constevalAbsoluteDouble(
                  (spectralCieRec709RedShort.x + spectralCieRec709RedShort.y + spectralCieRec709RedShort.z +
                   spectralCieRec709RedLong.x + spectralCieRec709RedLong.y + spectralCieRec709RedLong.z) -
                  1.0) < 1.0e-6);
static_assert(engine::branchlessMath::constevalAbsoluteDouble(
                  (spectralCieRec709GreenShort.x + spectralCieRec709GreenShort.y + spectralCieRec709GreenShort.z +
                   spectralCieRec709GreenLong.x + spectralCieRec709GreenLong.y + spectralCieRec709GreenLong.z) -
                  1.0) < 1.0e-6);
static_assert(engine::branchlessMath::constevalAbsoluteDouble(
                  (spectralCieRec709BlueShort.x + spectralCieRec709BlueShort.y + spectralCieRec709BlueShort.z +
                   spectralCieRec709BlueLong.x + spectralCieRec709BlueLong.y + spectralCieRec709BlueLong.z) -
                  1.0) < 1.0e-6);

// Piecewise-linear wavelength interpolation across Rec.709 primary centroids (450, 535, 615 nm) for smooth broadband
// spectra (Mie condensate extinction, silicate mineral absorption, and tint/albedo quantities).
[[nodiscard]] inline SpectralBandSix interpolateRgbToSpectralBandSix(const glm::dvec3& linearRgb) noexcept {
    constexpr double weightAt495 = (494.62 - 450.0) / 85.0;
    constexpr double weightAt578 = (578.43 - 535.0) / 80.0;
    return SpectralBandSix{
        .shortWavelengthBands =
            {
                linearRgb.z,
                linearRgb.z + (linearRgb.y - linearRgb.z) * weightAt495,
                linearRgb.y,
            },
        .longWavelengthBands =
            {
                linearRgb.y + (linearRgb.x - linearRgb.y) * weightAt578,
                linearRgb.x,
                linearRgb.x,
            },
    };
}

[[nodiscard]] inline glm::dvec3 projectSpectralBandSixRadianceToRgb(const SpectralBandSix& bands) noexcept {
    const double red = glm::dot(bands.shortWavelengthBands, spectralCieRec709RedShort) +
                       glm::dot(bands.longWavelengthBands, spectralCieRec709RedLong);
    const double green = glm::dot(bands.shortWavelengthBands, spectralCieRec709GreenShort) +
                         glm::dot(bands.longWavelengthBands, spectralCieRec709GreenLong);
    const double blue = glm::dot(bands.shortWavelengthBands, spectralCieRec709BlueShort) +
                        glm::dot(bands.longWavelengthBands, spectralCieRec709BlueLong);
    return glm::max(glm::dvec3{red, green, blue}, glm::dvec3{0.0});
}

// Evaluates exact 6-band CIE 1931 direct solar transmittance matching AtmosphericTransmittance.slang.
// Returns exact (1, 1, 1) when all optical depths are zero.
[[nodiscard]] inline glm::dvec3 evaluateSpectralDirectSolarTransmittanceRgb(
    double rayleighColumn, double mieColumn, double fogOpticalDepth, double rayleighOpticalDepth550Nanometers,
    const glm::dvec3& physicalMieAndAbsorptionRgb) noexcept {
    const SpectralBandSix mieAndAbsorption = interpolateRgbToSpectralBandSix(physicalMieAndAbsorptionRgb);
    const double safeRayleigh = std::max(0.0, rayleighOpticalDepth550Nanometers) * std::max(0.0, rayleighColumn);
    const double safeMie = std::max(0.0, mieColumn);
    const double safeFog = std::max(0.0, fogOpticalDepth);
    const glm::dvec3 opticalDepthShort =
        spectralRayleighCrossSectionShort * safeRayleigh + mieAndAbsorption.shortWavelengthBands * safeMie + safeFog;
    const glm::dvec3 opticalDepthLong =
        spectralRayleighCrossSectionLong * safeRayleigh + mieAndAbsorption.longWavelengthBands * safeMie + safeFog;
    const SpectralBandSix transmittance{
        .shortWavelengthBands =
            {
                std::exp(-opticalDepthShort.x),
                std::exp(-opticalDepthShort.y),
                std::exp(-opticalDepthShort.z),
            },
        .longWavelengthBands =
            {
                std::exp(-opticalDepthLong.x),
                std::exp(-opticalDepthLong.y),
                std::exp(-opticalDepthLong.z),
            },
    };
    return glm::clamp(projectSpectralBandSixRadianceToRgb(transmittance), glm::dvec3{0.0}, glm::dvec3{1.0});
}

// Evaluates D65-relative Planck blackbody spectral radiance across the 6 full-spectrum CIE 1931 bands (444.5..651.8 nm)
// calibrated to PhysicalCameraExposure.cpp (1.78 linear luminance at 1800 K, strictly 0 at <= 550 K).
// Stores the 3 short-band values in shortWavelengthBandsOut.xyz and 3 long-band values in longWavelengthBandsOut.xyz.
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

    // CODATA 2018 c_2 / lambda_k [K] precomputed via consteval in .rodata and exact D65-relative 1/(lambda_um^5 *
    // S_D65) calibration matching 1.78 linear luminance at 1800 K.
    constexpr std::array<double, 6U> bandD65RelativeScales{
        6873016.1269, 4072844.3185, 2808944.1147, 2118244.8189, 1681446.8617, 1395730.4727,
    };

    std::array<float, 6U> bandValues{};
    for (std::size_t bandIndex = 0U; bandIndex < 6U; ++bandIndex) {
        const double exponent = spectralBandSixSecondRadiationRatiosKelvin[bandIndex] * inverseTemperatureKelvin;
        if (exponent < 80.0) {
            bandValues[bandIndex] =
                static_cast<float>((bandD65RelativeScales[bandIndex] / (std::exp(exponent) - 1.0)) * combinedScale);
        }
    }
    shortWavelengthBandsOut = glm::vec4{bandValues[0U], bandValues[1U], bandValues[2U], 0.0f};
    longWavelengthBandsOut = glm::vec4{bandValues[3U], bandValues[4U], bandValues[5U], 0.0f};
}

inline constexpr double maximumOzoneColumnDobsonUnits = 3'000.0;

// Chappuis visible ozone absorption optical depth RGB scaled to 300 DU Earth reference (Brasseur & Solomon 2005;
// Bruneton & Neyret 2008; docs/credits.md). Strictly zero when ozoneColumnDobsonUnits <= 0.
[[nodiscard]] inline glm::vec3 computeChappuisOzoneAbsorptionOpticalDepthRgb(double ozoneColumnDobsonUnits) noexcept {
    if (!std::isfinite(ozoneColumnDobsonUnits) || !(ozoneColumnDobsonUnits > 0.0)) {
        return glm::vec3{0.0f, 0.0f, 0.0f};
    }
    const double clampedDobsonUnits = std::clamp(ozoneColumnDobsonUnits, 0.0, maximumOzoneColumnDobsonUnits);
    const float ozoneScale = static_cast<float>(clampedDobsonUnits / 300.0);
    return glm::vec3{0.024f, 0.022f, 0.0014f} * ozoneScale;
}

} // namespace derivean::render::world
