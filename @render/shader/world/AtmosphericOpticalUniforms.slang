#pragma once

// Matches AtmosphericOpticalUniforms.hpp byte-for-byte (64 bytes).
struct AtmosphericOpticalUniforms {
    // xyz: pressure & composition-scaled vertical Rayleigh optical depth RGB, w: Mie asymmetry g.
    float4 rayleighOpticalDepthAndMieAsymmetry;
    // xyz: pressure & aerosol/haze-scaled vertical Mie optical depth RGB, w: multi-scattering weight [0, 1].
    float4 mieOpticalDepthAndMultiScatterWeight;
    // xyz: vertical absorption / ozone optical depth RGB, w: diffuse sky-dome irradiance boost.
    float4 absorptionOpticalDepthAndSkyIrradianceBoost;
    // xyz: linear multiple-scattering sky/haze tint RGB, w: surface direct-sun atmospheric transmittance [0, 1].
    float4 multiScatterTintAndSurfaceSunTransmittance;
};
