#pragma once

// Shared radiometric solar irradiance convention across terrain, atmosphere, clouds, cirrus, and plumes:
// Lambertian surface radiance is albedo * (E_sun / pi) * cos(theta) = albedo * 1.15 * solarLuminosityScale * cos(theta),
// so collimated solar irradiance is E_sun = 1.15 * pi * solarLuminosityScale for all 4*pi-normalized phase functions.
static const float atmosphericPi = 3.14159265358979323846;
static const float atmosphericInverseFourPi = 1.0 / (4.0 * atmosphericPi);
static const float referenceSolarIrradianceOverPi = 1.15;
static const float referenceSolarIrradianceScale = referenceSolarIrradianceOverPi * atmosphericPi;

// Matches AtmosphericOpticalUniforms.hpp byte-for-byte (192 bytes).
struct AtmosphericOpticalUniforms {
    // xyz: pressure & composition-scaled vertical Rayleigh optical depth RGB (y == 550 nm reference), w: Mie g.
    float4 rayleighOpticalDepthAndMieAsymmetry;
    // xyz: upper-atmosphere vertical Mie optical depth RGB (partitioned from ground fog), w: multi-scattering weight [0, 1].
    float4 mieOpticalDepthAndMultiScatterWeight;
    // xyz: vertical absorption optical depth RGB (silicate + 3-band Chappuis summary), w: diffuse sky-dome irradiance boost.
    float4 absorptionOpticalDepthAndSkyIrradianceBoost;
    // xyz: linear multiple-scattering sky/haze tint RGB, w: diagnostic vertical zenith direct-sun transmittance [0, 1]
    // (read by CPU diagnostics and contract checks; GPU shaders evaluate per-ray spherical Beer-Lambert transmittance).
    float4 multiScatterTintAndSurfaceSunTransmittance;
    // xyz: lower-boundary Planck thermal radiance RGB (0 if T <= 550 K or vacuum), w: ground fog extinction [1/m].
    float4 lowerBoundaryThermalRadianceAndFogExtinction;
    // xyz: volumetric ground fog linear scattering albedo RGB, w: ground fog exponential scale height [m].
    float4 groundFogAlbedoAndScaleHeightMeters;
    // x: cloud base altitude [m], y: cloud thickness [m], z: fractional cloud coverage [0, 1], w: peak extinction [1/m].
    float4 cloudDeckAltitudeCoverageAndExtinction;
    // xyz: volumetric cloud linear scattering albedo RGB, w: cloud forward Henyey-Greenstein asymmetry g.
    float4 cloudAlbedoAndPhaseAsymmetry;
    // x: high ice-cirrus altitude [m], y: normal optical depth peak, z: coverage [0, 1], w: forward phase asymmetry g.
    float4 highCirrusAltitudeOpticalDepthCoverageAndAsymmetry;
    // D65-relative Planck thermal radiance across 8 CIE 1931 visible bands [380, 740] nm:
    // short (420.9, 450.5, 484.1, 524.6 nm in xyzw) and long (558.2, 591.8, 625.5, 663.4 nm in xyzw).
    float4 lowerBoundaryThermalSpectralShort;
    float4 lowerBoundaryThermalSpectralLong;
    // x: stratospheric Chappuis ozone column scale (ozoneDobsonUnits / 300.0, 0 when ozone absent),
    // y: stratospheric ozone tent peak altitude [m], z: stratospheric ozone tent half-width [m],
    // w: upper-atmosphere thermospheric emission activity scale [0, 1].
    float4 stratosphericOzoneAndUpperAtmosphere;
};
