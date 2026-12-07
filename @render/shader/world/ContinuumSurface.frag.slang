#include "simulation/PhaseEquilibriumCommon.slang"

struct WorldFragmentUniforms {
    float4 viewFlags;        // x = isOrbitalGlobe [0/1], y = isSurfaceHorizon [0/1], z = domain3ClipHalfSpanMeters
    float4 shadingDirection; // xyz = normalized key orientation vector
    float4 horizonClipCenter;// xy = (-remEast3, -remNorth3) center of translated D3 footprint
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<WorldFragmentUniforms> worldFragmentUniforms : register(b0, space3);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space2);
#else
ConstantBuffer<WorldFragmentUniforms> worldFragmentUniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
#endif

struct VertexOutput {
    float4 clipPosition : SV_Position;
    float3 normalDirection : TEXCOORD0;
    float temperatureKelvin : TEXCOORD1;
    float elevationOffsetMeters : TEXCOORD2;
    float materialTableIndex : TEXCOORD3;
    float ambientOcclusionFactor : TEXCOORD4;
    float2 cellCoordinate : TEXCOORD5;
    float smoothSurfaceFactor : TEXCOORD6;
};

// Planck spectral radiance B_lambda(wavelengthMeters, temperatureKelvin) exposed at 1800 K (Planck 1901).
// Naturally evaluates to 0.0 for ambient-temperature materials (Water, Sand, Snow, cooled rock) while
// preserving visible incandescence from cherry-red (~1250 K) through orange (~1600 K) to yellow-white (>2300 K).
float evaluateNormalizedPlanckBand(float wavelengthMeters, float temperatureKelvin) {
    if (temperatureKelvin < 700.0) {
        return 0.0;
    }
    const float secondRadiationConstant = 0.0143877688;
    const float exponent = min(secondRadiationConstant / (wavelengthMeters * temperatureKelvin), 60.0);
    const float referenceExponent = secondRadiationConstant / (wavelengthMeters * 1800.0);
    return (exp(referenceExponent) - 1.0) / max(exp(exponent) - 1.0, 1.0e-6);
}

float3 computePhysicalBlackbodyLinearColor(float temperatureKelvin) {
    const float redBand = evaluateNormalizedPlanckBand(6.50e-7, temperatureKelvin);
    const float greenBand = evaluateNormalizedPlanckBand(5.45e-7, temperatureKelvin);
    const float blueBand = evaluateNormalizedPlanckBand(4.60e-7, temperatureKelvin);
    return float3(redBand * 1.45, greenBand * 0.32, blueBand * 0.045);
}

[shader("fragment")]
float4 fsMain(VertexOutput input) : SV_Target {
    const bool isOrbitalGlobeView = (worldFragmentUniforms.viewFlags.x > 0.5);
    const bool isSurfaceHorizonPass = (worldFragmentUniforms.viewFlags.y > 0.5);
    if (isSurfaceHorizonPass) {
        const float2 relativeToDomain3Center =
            input.cellCoordinate - worldFragmentUniforms.horizonClipCenter.xy;
        const float clipHalfSpan = worldFragmentUniforms.viewFlags.z;
        if (abs(relativeToDomain3Center.x) < clipHalfSpan &&
            abs(relativeToDomain3Center.y) < clipHalfSpan) {
            discard;
        }
    }

    uint materialIndex = min(uint(input.materialTableIndex + 0.5), 127u);
    float surfaceTemperatureKelvin = input.temperatureKelvin;
    if (isSurfaceHorizonPass) {
        // Equilibrate interpolated Delaunay specific enthalpy per pixel so solid crust / molten volcanic
        // hotspot boundaries on the 1:1 horizon match authoritative phase equilibrium seamlessly (#107).
        const uint thermoMaterialIndex = resolveThermodynamicMaterialIndex(materialIndex, materialTable);
        const GpuMaterialParameters thermoMaterial = materialTable[thermoMaterialIndex];
        const float minEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
        const float maxEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
        const float clampedEnthalpy = clamp(input.temperatureKelvin, minEnthalpy, maxEnthalpy);
        float solidFraction = 0.0;
        bool isLocked = false;
        equilibratePhaseFromEnthalpy(
            clampedEnthalpy,
            thermoMaterial,
            thermoMaterialIndex,
            surfaceTemperatureKelvin,
            solidFraction,
            materialIndex,
            isLocked
        );
    }
    const GpuMaterialParameters material = materialTable[materialIndex];

    const float3 unitNormal = normalize(input.normalDirection);
    const float3 sunDirection = normalize(worldFragmentUniforms.shadingDirection.xyz);
    const float sunCosine = dot(unitNormal, sunDirection);
    const float directSunFactor = max(sunCosine, 0.0);
    // Smooth twilight transition across the physical day/night terminator (-0.08..+0.05 rad).
    const float terminatorEnvelope = smoothstep(-0.10, 0.08, sunCosine);

    const float borderDistance = min(
        min(input.cellCoordinate.x, 1.0 - input.cellCoordinate.x),
        min(input.cellCoordinate.y, 1.0 - input.cellCoordinate.y)
    );
    const float voxelEdgeFactor = lerp(0.975, 1.0, smoothstep(0.0, 0.04, borderDistance));
    const float edgeFactor = isSurfaceHorizonPass
        ? 1.0
        : (isOrbitalGlobeView
            ? lerp(0.88, 1.0, smoothstep(0.0, 0.08, borderDistance))
            : lerp(voxelEdgeFactor, 1.0, clamp(input.smoothSurfaceFactor, 0.0, 1.0)));

    // Universal material shading: authoritative solar reflected radiance (with subtle starlight ambient
    // on the night hemisphere) + physical Planck thermal blackbody emission (visible on both day & night sides).
    const float3 twilightTint = float3(1.0, 0.72, 0.48) * (0.08 * terminatorEnvelope * (1.0 - directSunFactor));
    const float3 reflectedRadiance =
        material.opticalSurfaceAndEmission.xyz * (0.045 + 1.05 * directSunFactor) +
        material.opticalSurfaceAndEmission.xyz * twilightTint;
    const float3 thermalEmissionRadiance =
        computePhysicalBlackbodyLinearColor(surfaceTemperatureKelvin) * material.opticalSurfaceAndEmission.w;
    const float3 shadedRadiance =
        (reflectedRadiance * 0.55 + thermalEmissionRadiance) * input.ambientOcclusionFactor * edgeFactor;

    // Reinhard (2002) photographic luminance compression.
    float3 linearColor = shadedRadiance / (1.0 + shadedRadiance);

    if (isOrbitalGlobeView && input.ambientOcclusionFactor > 1.2 && borderDistance < 0.12) {
        linearColor = float3(0.15, 0.95, 1.0);
    }

    const float3 displayColor = pow(max(linearColor, float3(0.0, 0.0, 0.0)), float3(1.0 / 2.2, 1.0 / 2.2, 1.0 / 2.2));
    return float4(displayColor, 1.0);
}
