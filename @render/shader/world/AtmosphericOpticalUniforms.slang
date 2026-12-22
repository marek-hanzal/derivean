#pragma once

// Matches AtmosphericOpticalUniforms.hpp byte-for-byte (144 bytes).
struct AtmosphericOpticalUniforms {
    // xyz: pressure & composition-scaled vertical Rayleigh optical depth RGB, w: Mie asymmetry g.
    float4 rayleighOpticalDepthAndMieAsymmetry;
    // xyz: pressure & condensate-scaled vertical Mie optical depth RGB, w: multi-scattering weight [0, 1].
    float4 mieOpticalDepthAndMultiScatterWeight;
    // xyz: vertical absorption optical depth RGB, w: diffuse sky-dome irradiance boost.
    float4 absorptionOpticalDepthAndSkyIrradianceBoost;
    // xyz: linear multiple-scattering sky/haze tint RGB, w: surface direct-sun atmospheric transmittance [0, 1].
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
};
