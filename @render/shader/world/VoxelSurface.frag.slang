struct WorldFragmentUniforms {
    float4 renderParameters; // x = diagnosticRenderMode, y = elevationHalfRangeMeters, z = flowSpeedScale, w = isOrbitalGlobeView
    float4 cameraDirection;  // xyz = normalized view vector from origin or key shading light direction
};

[[vk::binding(0, 3)]] ConstantBuffer<WorldFragmentUniforms> worldFragmentUniforms : register(b0, space3);

struct VertexOutput {
    float4 clipPosition : SV_Position;
    float3 normalDirection : TEXCOORD0;
    float temperatureKelvin : TEXCOORD1;
    float elevationOffsetMeters : TEXCOORD2;
    float flowSpeedMetersPerSecond : TEXCOORD3;
    float ambientOcclusionFactor : TEXCOORD4;
    float2 cellCoordinate : TEXCOORD5;
};

// Planck spectral radiance B_lambda(wavelengthMeters, temperatureKelvin) relative to 2250 K reference (Planck 1901).
float evaluateNormalizedPlanckBand(float wavelengthMeters, float temperatureKelvin) {
    const float secondRadiationConstant = 0.0143877688;
    const float clampedTemperature = max(temperatureKelvin, 700.0);
    const float exponent = min(secondRadiationConstant / (wavelengthMeters * clampedTemperature), 60.0);
    const float referenceExponent = secondRadiationConstant / (wavelengthMeters * 2250.0);
    return (exp(referenceExponent) - 1.0) / max(exp(exponent) - 1.0, 1.0e-6);
}

float3 computePhysicalBlackbodyLinearColor(float temperatureKelvin) {
    const float redBand = evaluateNormalizedPlanckBand(6.50e-7, temperatureKelvin);
    const float greenBand = evaluateNormalizedPlanckBand(5.45e-7, temperatureKelvin);
    const float blueBand = evaluateNormalizedPlanckBand(4.60e-7, temperatureKelvin);
    // Relative RGB luminance weighting at 2250 K blackbody chromaticity (deep incandescent orange-gold).
    return float3(redBand * 1.45, greenBand * 0.42, blueBand * 0.085);
}

float3 evaluateDivergingHeatmap(float normalizedValue) {
    const float clampedValue = clamp(normalizedValue, -1.0, 1.0);
    const float3 lowColor = float3(0.08, 0.30, 0.85);
    const float3 middleColor = float3(0.18, 0.22, 0.28);
    const float3 highColor = float3(0.98, 0.52, 0.08);
    if (clampedValue < 0.0) {
        return lerp(middleColor, lowColor, -clampedValue);
    }
    return lerp(middleColor, highColor, clampedValue);
}

float3 evaluateThermalHeatmap(float normalizedValue) {
    const float value = clamp(normalizedValue, 0.0, 1.0);
    const float3 stop0 = float3(0.05, 0.04, 0.18);
    const float3 stop1 = float3(0.55, 0.09, 0.35);
    const float3 stop2 = float3(0.95, 0.42, 0.06);
    const float3 stop3 = float3(1.00, 0.96, 0.68);
    if (value < 0.333) {
        return lerp(stop0, stop1, value * 3.0);
    }
    if (value < 0.666) {
        return lerp(stop1, stop2, (value - 0.333) * 3.0);
    }
    return lerp(stop2, stop3, (value - 0.666) * 3.0);
}

float3 evaluateSpeedHeatmap(float normalizedValue) {
    const float value = clamp(normalizedValue, 0.0, 1.0);
    const float3 stop0 = float3(0.05, 0.10, 0.20);
    const float3 stop1 = float3(0.06, 0.56, 0.58);
    const float3 stop2 = float3(0.96, 0.86, 0.16);
    if (value < 0.5) {
        return lerp(stop0, stop1, value * 2.0);
    }
    return lerp(stop1, stop2, (value - 0.5) * 2.0);
}

[shader("fragment")]
float4 fsMain(VertexOutput input) : SV_Target {
    const float3 unitNormal = normalize(input.normalDirection);
    const float3 lightDirection = normalize(worldFragmentUniforms.cameraDirection.xyz);
    const float hemisphereShade = 0.68 + 0.32 * max(dot(unitNormal, lightDirection), 0.0);

    // Subtle crisp cell boundary cue so 0.125 m voxels, 1/16 vertical lips, and cubed-sphere cells stay legible.
    const float borderDistance = min(
        min(input.cellCoordinate.x, 1.0 - input.cellCoordinate.x),
        min(input.cellCoordinate.y, 1.0 - input.cellCoordinate.y)
    );
    const float edgeFactor = lerp(0.84, 1.0, smoothstep(0.0, 0.06, borderDistance));

    const int renderMode = int(worldFragmentUniforms.renderParameters.x + 0.5);
    float3 linearColor = float3(0.0, 0.0, 0.0);

    if (renderMode == 0) {
        // Physical blackbody radiance scaled with surface orientation and neighbor occlusion (Reinhard 2002 tone map).
        const float3 emissionRadiance = computePhysicalBlackbodyLinearColor(input.temperatureKelvin);
        const float directionalWeight = (worldFragmentUniforms.renderParameters.w > 0.5)
            ? (0.82 + 0.18 * hemisphereShade)
            : (0.72 + 0.28 * hemisphereShade);
        const float3 shadedRadiance = emissionRadiance * directionalWeight * input.ambientOcclusionFactor * edgeFactor;
        linearColor = shadedRadiance / (1.0 + shadedRadiance);
    } else if (renderMode == 1) {
        const float halfRange = max(worldFragmentUniforms.renderParameters.y, 0.05);
        linearColor = evaluateDivergingHeatmap(input.elevationOffsetMeters / halfRange) * hemisphereShade * input.ambientOcclusionFactor * edgeFactor;
    } else if (renderMode == 2) {
        const float normalizedTemperature = (input.temperatureKelvin - 1750.0) / 850.0;
        linearColor = evaluateThermalHeatmap(normalizedTemperature) * hemisphereShade * input.ambientOcclusionFactor * edgeFactor;
    } else {
        const float speedScale = max(worldFragmentUniforms.renderParameters.z, 0.05);
        linearColor = evaluateSpeedHeatmap(input.flowSpeedMetersPerSecond / speedScale) * hemisphereShade * input.ambientOcclusionFactor * edgeFactor;
    }

    // Highlight landed cell border subtly on the orbital globe (ambientOcclusionFactor > 1.2 marks landed cell).
    if (input.ambientOcclusionFactor > 1.2 && borderDistance < 0.12) {
        linearColor = float3(0.15, 0.95, 1.0);
    }

    const float3 displayColor = pow(max(linearColor, float3(0.0, 0.0, 0.0)), float3(1.0 / 2.2, 1.0 / 2.2, 1.0 / 2.2));
    return float4(displayColor, 1.0);
}
