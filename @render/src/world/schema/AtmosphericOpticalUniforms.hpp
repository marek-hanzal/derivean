#pragma once

#include <algorithm>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches AtmosphericOpticalUniforms in AtmosphericOpticalUniforms.slang byte-for-byte (192 bytes).
// Carries composition-driven Rayleigh/Mie/absorption optical depths, multiple-scattering tint, lower-boundary Planck
// thermal radiance (linear RGB and 8-band [380, 740] nm D65-relative CIE 1931 spectrum), stratospheric Chappuis ozone
// layer profile, height-stratified volumetric ground fog, authoritative H2O / silicate volumetric cloud decks, and
// freezing-tropopause high-altitude ice cirrus sheets computed strictly from PlanetColumns::atmosphere and mean
// surface temperature (Sneep & Ubachs 2005; Bruneton & Neyret 2008; Hillaire 2020; Burkholder & Talukdar 1994;
// Chandrasekhar 1960; Schneider & Vos 2015; ISO/CIE 11664-2:2022).
struct alignas(16) AtmosphericOpticalUniforms {
    // xyz: vertical Rayleigh optical depth RGB (y == 550 nm reference tau_R), w: Mie phase asymmetry g.
    glm::vec4 rayleighOpticalDepthAndMieAsymmetry{0.0f, 0.0f, 0.0f, 0.74f};
    // xyz: upper-atmosphere vertical Mie optical depth RGB (partitioned from ground fog), w: multi-scattering weight
    // [0, 1].
    glm::vec4 mieOpticalDepthAndMultiScatterWeight{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: vertical absorption optical depth RGB (silicate mineral condensate + 3-band Chappuis summary), w: diffuse
    // sky-dome boost.
    glm::vec4 absorptionOpticalDepthAndSkyIrradianceBoost{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: linear multiple-scattering sky/haze tint RGB, w: diagnostic vertical zenith direct-sun transmittance [0, 1]
    // (read by CPU diagnostics and contract checks; GPU shaders evaluate per-ray spherical Beer-Lambert transmittance).
    glm::vec4 multiScatterTintAndSurfaceSunTransmittance{1.0f, 1.0f, 1.0f, 1.0f};
    // xyz: lower-boundary Planck blackbody radiance RGB (0 when T <= 550 K or vacuum), w: ground fog extinction [1/m].
    glm::vec4 lowerBoundaryThermalRadianceAndFogExtinction{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: volumetric ground fog linear scattering albedo RGB, w: ground fog exponential scale height [m].
    glm::vec4 groundFogAlbedoAndScaleHeightMeters{0.92f, 0.96f, 1.00f, 1200.0f};
    // x: cloud base altitude [m], y: cloud thickness [m], z: fractional cloud coverage [0, 1], w: peak extinction
    // [1/m].
    glm::vec4 cloudDeckAltitudeCoverageAndExtinction{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: volumetric cloud linear scattering albedo RGB, w: cloud forward Henyey-Greenstein asymmetry g.
    glm::vec4 cloudAlbedoAndPhaseAsymmetry{0.96f, 0.98f, 1.00f, 0.76f};
    // x: high ice-cirrus altitude [m], y: normal optical depth peak, z: coverage [0, 1], w: forward phase asymmetry g.
    glm::vec4 highCirrusAltitudeOpticalDepthCoverageAndAsymmetry{0.0f, 0.0f, 0.0f, 0.78f};
    // D65-relative Planck thermal radiance across 8 CIE 1931 visible bands [380, 740] nm:
    // short (420.9, 450.5, 484.1, 524.6 nm in xyzw) and long (558.2, 591.8, 625.5, 663.4 nm in xyzw).
    glm::vec4 lowerBoundaryThermalSpectralShort{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 lowerBoundaryThermalSpectralLong{0.0f, 0.0f, 0.0f, 0.0f};
    // x: stratospheric Chappuis ozone column scale (ozoneDobsonUnits / 300.0, 0 when ozone absent),
    // y: stratospheric ozone tent peak altitude [m] (25 km * H / 8.4 km),
    // z: stratospheric ozone tent half-width [m] (15 km * H / 8.4 km),
    // w: upper-atmosphere thermospheric emission activity scale [0, 1].
    glm::vec4 stratosphericOzoneAndUpperAtmosphere{0.0f, 0.0f, 0.0f, 0.0f};

    [[nodiscard]] bool operator==(const AtmosphericOpticalUniforms& other) const noexcept {
        return rayleighOpticalDepthAndMieAsymmetry == other.rayleighOpticalDepthAndMieAsymmetry &&
               mieOpticalDepthAndMultiScatterWeight == other.mieOpticalDepthAndMultiScatterWeight &&
               absorptionOpticalDepthAndSkyIrradianceBoost == other.absorptionOpticalDepthAndSkyIrradianceBoost &&
               multiScatterTintAndSurfaceSunTransmittance == other.multiScatterTintAndSurfaceSunTransmittance &&
               lowerBoundaryThermalRadianceAndFogExtinction == other.lowerBoundaryThermalRadianceAndFogExtinction &&
               groundFogAlbedoAndScaleHeightMeters == other.groundFogAlbedoAndScaleHeightMeters &&
               cloudDeckAltitudeCoverageAndExtinction == other.cloudDeckAltitudeCoverageAndExtinction &&
               cloudAlbedoAndPhaseAsymmetry == other.cloudAlbedoAndPhaseAsymmetry &&
               highCirrusAltitudeOpticalDepthCoverageAndAsymmetry ==
                   other.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry &&
               lowerBoundaryThermalSpectralShort == other.lowerBoundaryThermalSpectralShort &&
               lowerBoundaryThermalSpectralLong == other.lowerBoundaryThermalSpectralLong &&
               stratosphericOzoneAndUpperAtmosphere == other.stratosphericOzoneAndUpperAtmosphere;
    }
};

static_assert(sizeof(AtmosphericOpticalUniforms) == 192U);

struct ExtractedCloudDeckParameters {
    float baseAltitudeMeters = 0.0f;
    float thicknessMeters = 0.0f;
    float coverage = 0.0f;
    float peakExtinctionPerMeter = 0.0f;
};

[[nodiscard]] inline ExtractedCloudDeckParameters extractCloudDeckParameters(
    const AtmosphericOpticalUniforms& optics) noexcept {
    return ExtractedCloudDeckParameters{
        .baseAltitudeMeters = optics.cloudDeckAltitudeCoverageAndExtinction.x,
        .thicknessMeters = std::max(optics.cloudDeckAltitudeCoverageAndExtinction.y, 0.0f),
        .coverage = std::clamp(optics.cloudDeckAltitudeCoverageAndExtinction.z, 0.0f, 1.0f),
        .peakExtinctionPerMeter = std::max(optics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0f),
    };
}

} // namespace derivean::render::world
