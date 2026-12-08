#pragma once

#include "world/ScientificColormapCommon.slang"
#include "world/WorldSurfaceVertex.slang"

float3 applyOrbitalScientificRelief(
    VertexOutput input, uint orbitalDiagnosticOverlayMode, float3 orbitalRadialDirection, float3 geometricNormal
) {
    // Fast uniform GPU-only perceptually uniform scientific overlay path with subtle cartographic relief
    // hillshading (van der Walt & Smith 2015; Crameri et al. 2020), bypassing unused surface micro-normals,
    // 4-cascade shadows, Planck spectral integration, Fresnel, and AgX tone mapping (#97 Pass 2).
    const float3 radialNormal = orbitalRadialDirection;
    const float3 poleAxis = float3(0.0, 1.0, 0.0);
    const float3 eastCandidate = cross(poleAxis, radialNormal);
    const float eastLength = length(eastCandidate);
    const float3 localEast = (eastLength > 1.0e-4) ? (eastCandidate / eastLength) : float3(1.0, 0.0, 0.0);
    const float3 localNorth = normalize(cross(radialNormal, localEast));
    const float3 northwestKeyLight = normalize(radialNormal * 0.72 + localNorth * 0.48 - localEast * 0.48);
    const float reliefHillshade = max(dot(geometricNormal, northwestKeyLight), 0.0);
    const float reliefModulation = 0.84 + 0.22 * reliefHillshade;
    const float3 scientificLinearRgb = evaluateOrbitalDiagnosticOverlayLinearRgb(
        orbitalDiagnosticOverlayMode,
        input.orbitalOpticsOrHorizonWeightsAndDepth.x,
        worldFragmentUniforms.orbitalDiagnosticParameters.y
    );
    // Keep a given heat flux at the same display color on every slope.
    return orbitalDiagnosticOverlayMode == geothermalFluxOverlayMode
        ? scientificLinearRgb
        : saturate(scientificLinearRgb * reliefModulation);
}
