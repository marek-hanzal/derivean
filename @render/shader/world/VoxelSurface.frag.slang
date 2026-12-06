struct WorldFragmentUniforms {
    float4 viewFlags;        // x = isOrbitalGlobeView [0/1]
    float4 shadingDirection; // xyz = normalized key orientation vector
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

// Planck spectral radiance B_lambda(wavelengthMeters, temperatureKelvin) relative to 2200 K reference (Planck 1901).
float evaluateNormalizedPlanckBand(float wavelengthMeters, float temperatureKelvin) {
    const float secondRadiationConstant = 0.0143877688;
    const float clampedTemperature = max(temperatureKelvin, 700.0);
    const float exponent = min(secondRadiationConstant / (wavelengthMeters * clampedTemperature), 60.0);
    const float referenceExponent = secondRadiationConstant / (wavelengthMeters * 2200.0);
    return (exp(referenceExponent) - 1.0) / max(exp(exponent) - 1.0, 1.0e-6);
}

float3 computePhysicalBlackbodyLinearColor(float temperatureKelvin) {
    const float redBand = evaluateNormalizedPlanckBand(6.50e-7, temperatureKelvin);
    const float greenBand = evaluateNormalizedPlanckBand(5.45e-7, temperatureKelvin);
    const float blueBand = evaluateNormalizedPlanckBand(4.60e-7, temperatureKelvin);
    return float3(redBand * 1.55, greenBand * 0.42, blueBand * 0.075);
}

[shader("fragment")]
float4 fsMain(VertexOutput input) : SV_Target {
    const float3 unitNormal = normalize(input.normalDirection);
    const float3 lightDirection = normalize(worldFragmentUniforms.shadingDirection.xyz);
    const float hemisphereShade = 0.62 + 0.38 * max(dot(unitNormal, lightDirection), 0.0);

    const bool isOrbitalGlobeView = (worldFragmentUniforms.viewFlags.x > 0.5);
    const float borderDistance = min(
        min(input.cellCoordinate.x, 1.0 - input.cellCoordinate.x),
        min(input.cellCoordinate.y, 1.0 - input.cellCoordinate.y)
    );

    // Subtle crisp Voronoi cell border on the orbital globe; clean relief shading on the surface (no grid lines).
    const float edgeFactor = isOrbitalGlobeView
        ? lerp(0.88, 1.0, smoothstep(0.0, 0.08, borderDistance))
        : lerp(0.965, 1.0, smoothstep(0.0, 0.04, borderDistance));

    const float3 emissionRadiance = computePhysicalBlackbodyLinearColor(input.temperatureKelvin);
    const float directionalWeight = isOrbitalGlobeView
        ? (0.84 + 0.16 * hemisphereShade)
        : (0.68 + 0.32 * hemisphereShade);
    const float3 shadedRadiance = emissionRadiance * directionalWeight * input.ambientOcclusionFactor * edgeFactor;

    // Reinhard (2002) photographic luminance compression for incandescent molten silicate emission.
    float3 linearColor = shadedRadiance / (1.0 + shadedRadiance);

    // Highlight landed Voronoi cell outline cleanly on the orbital globe.
    if (isOrbitalGlobeView && input.ambientOcclusionFactor > 1.2 && borderDistance < 0.12) {
        linearColor = float3(0.15, 0.95, 1.0);
    }

    const float3 displayColor = pow(max(linearColor, float3(0.0, 0.0, 0.0)), float3(1.0 / 2.2, 1.0 / 2.2, 1.0 / 2.2));
    return float4(displayColor, 1.0);
}
