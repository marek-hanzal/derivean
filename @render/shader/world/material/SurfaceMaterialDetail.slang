#pragma once

struct SurfaceMaterialDetail {
    float3 texturedAlbedo;
    float3 shadingNormal;
    float3 rawBlackbody;
    float magmaSkinBlendWeight;
    float organicMacroNoise;
    float surfaceGrainTone;
};

SurfaceMaterialDetail evaluateSurfaceMaterialDetail(
    VertexOutput input, GpuMaterialParameters material, float surfaceTemperatureKelvin,
    bool isOrbitalGlobeView, bool isSurfaceHorizonPass, float3 geometricNormal, float atmosphericWeight
) {
    const float3 baseAlbedo = isOrbitalGlobeView
        ? input.orbitalOpticsOrHorizonWeightsAndDepth.xyz
        : material.opticalSurfaceAndEmission.xyz;
    const float materialEmissivity = isOrbitalGlobeView
        ? input.orbitalOpticsOrHorizonWeightsAndDepth.w
        : material.opticalSurfaceAndEmission.w;

    // Physical Planck + CIE 1931 blackbody thermal emission (visible on both day & night sides).
    const float3 rawBlackbody =
        computePhysicalBlackbodyLinearColor(surfaceTemperatureKelvin) * materialEmissivity;
    // The active optical material slot carries the rheological phase of both the local mesh and horizon.
    const float rheologyModel = material.rheologyParameters.x;
    const bool usesMagmaSkinContrast =
        !isOrbitalGlobeView && rheologyModel == kVogelFulcherMeltRheologyModel;
    // Crust contrast fades with the surface view, leaving the same Planck emission as the orbital globe.
    const float magmaSkinBlendWeight = usesMagmaSkinContrast
        ? atmosphericWeight * smoothstep(1.0e-5, 2.0e-3, rawBlackbody.x)
        : 0.0;

    const bool usesMineralSurfaceGrain = !isOrbitalGlobeView &&
        (rheologyModel == granularCoulombRheologyModel || rheologyModel == rigidSolidRheologyModel);
    // Take derivatives across the whole pixel quad before branching on its material slots.
    const float3 surfaceFootprintMeters = fwidth(input.surfaceLocalPosition);
    float organicMacroNoise = 0.5;
    float2 microSlope = float2(0.0);
    const float surfaceGrainTone = usesMineralSurfaceGrain || magmaSkinBlendWeight > 0.0
        ? evaluateWorldAnchoredSurfaceGrain(
            input.surfaceLocalPosition, geometricNormal, surfaceFootprintMeters, worldFragmentUniforms.surfaceGrain,
            organicMacroNoise, microSlope
        )
        : 1.0;
    const float3 texturedAlbedo = baseAlbedo * (usesMineralSurfaceGrain ? surfaceGrainTone : 1.0);
    // Liquid waves and planar column walls use their geometric normals for lighting.
    const bool isPlanarColumnWall = !isSurfaceHorizonPass && geometricNormal.y == 0.0;
    const float3 shadingNormal = usesMineralSurfaceGrain && !isPlanarColumnWall
        ? normalize(geometricNormal + float3(-microSlope.x, 0.0, -microSlope.y) * (0.22 * atmosphericWeight))
        : geometricNormal;
    SurfaceMaterialDetail detail;
    detail.texturedAlbedo = texturedAlbedo;
    detail.shadingNormal = shadingNormal;
    detail.rawBlackbody = rawBlackbody;
    detail.magmaSkinBlendWeight = magmaSkinBlendWeight;
    detail.organicMacroNoise = organicMacroNoise;
    detail.surfaceGrainTone = surfaceGrainTone;
    return detail;
}
