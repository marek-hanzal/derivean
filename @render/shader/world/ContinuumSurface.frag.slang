#include "simulation/PhaseEquilibriumCommon.slang"

struct WorldFragmentUniforms {
    float4 viewFlags;        // x = isOrbitalGlobe [0/1], y = isSurfaceHorizon [0/1], z = domain3ClipHalfSpanMeters
    float4 shadingDirection; // xyz = normalized key orientation vector
    float4 horizonClipCenter;// xy = (-remEast3, -remNorth3) center of translated D3 footprint
    float4 grainOriginMeters;// xy = wrapped anchor world (east, north) m for locked per-voxel grain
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
    float3 surfaceLocalPosition : TEXCOORD7;
};

// Deterministic world-anchored 3D lattice hash & value noise (faded via fwidth before sub-pixel aliasing)
// providing per-voxel rock/crust grain and multi-scale surface readability without inventing matter.
float hash3ToUnit(float3 p) {
    float3 q = frac(p * float3(0.1031, 0.1030, 0.0973));
    q += dot(q, q.yxz + 33.33);
    return frac((q.x + q.y) * q.z);
}

float valueNoise2D(float2 p) {
    const float2 i = floor(p);
    const float2 f = frac(p);
    const float2 u = f * f * (3.0 - 2.0 * f);
    const float a = hash3ToUnit(float3(i.x, 0.0, i.y));
    const float b = hash3ToUnit(float3(i.x + 1.0, 0.0, i.y));
    const float c = hash3ToUnit(float3(i.x, 0.0, i.y + 1.0));
    const float d = hash3ToUnit(float3(i.x + 1.0, 0.0, i.y + 1.0));
    return lerp(lerp(a, b, u.x), lerp(c, d, u.x), u.y);
}

float evaluateWorldAnchoredSurfaceGrain(float3 worldPosMeters, float3 unitNormal) {
    // 1. Per-voxel 0.125 m lattice tone + subtle bevel seam + sub-voxel mineral specks (original DeRivean trick).
    const float3 voxelCell = worldPosMeters * 8.0;
    const float voxelFootprint = max(max(fwidth(voxelCell.x), fwidth(voxelCell.y)), fwidth(voxelCell.z));
    float tone = 1.0;
    if (voxelFootprint < 0.65) {
        const float3 cube = floor(voxelCell);
        const float own = hash3ToUnit(cube - 2048.0 * floor(cube / 2048.0));
        const float3 f = frac(voxelCell);
        const float3 within = min(f, 1.0 - f) + abs(unitNormal);
        const float seam = smoothstep(0.02, 0.10, min(min(within.x, within.y), within.z));
        const float voxelFade = 1.0 - smoothstep(0.16, 0.65, voxelFootprint);
        tone += voxelFade * ((own - 0.5) * 0.16 - (1.0 - seam) * 0.045);
    }
    if (voxelFootprint < 0.14) {
        const float3 c4 = floor(voxelCell * 4.0);
        const float coarse = hash3ToUnit(c4 - 4096.0 * floor(c4 / 4096.0));
        const float specks = (coarse - 0.5) * 0.6 + step(0.92, coarse) * 0.45 - step(coarse, 0.08) * 0.45;
        tone += specks * (1.0 - smoothstep(0.04, 0.14, voxelFootprint)) * 0.11;
    }

    // 2. Multi-scale Nyquist-filtered rock/crust mottling (1 m, 8 m, 64 m) so hills, ridges, and travel speed
    // remain crisp and legible across D0..D3 and the distant horizon without aliasing or swimming.
    const float2 xz = worldPosMeters.xz;
    const float fp1m = max(fwidth(xz.x), fwidth(xz.y));
    if (fp1m < 0.85) {
        const float n1 = valueNoise2D(xz);
        tone += (n1 - 0.5) * 0.12 * (1.0 - smoothstep(0.20, 0.85, fp1m));
    }
    const float fp8m = fp1m * 0.125;
    if (fp8m < 0.85) {
        const float n8 = valueNoise2D(xz * 0.125 + float2(17.3, 9.1));
        tone += (n8 - 0.5) * 0.15 * (1.0 - smoothstep(0.20, 0.85, fp8m));
    }
    const float fp64m = fp1m * 0.015625;
    if (fp64m < 0.85) {
        const float n64 = valueNoise2D(xz * 0.015625 + float2(43.7, 29.4));
        tone += (n64 - 0.5) * 0.14 * (1.0 - smoothstep(0.20, 0.85, fp64m));
    }
    return clamp(tone, 0.68, 1.32);
}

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

    // World-anchored per-voxel grain and multi-scale rock/crust mottling (never applied on orbital globe).
    const float3 worldAnchoredPos = input.surfaceLocalPosition + float3(
        worldFragmentUniforms.grainOriginMeters.x,
        0.0,
        -worldFragmentUniforms.grainOriginMeters.y
    );
    const float surfaceGrainTone = isOrbitalGlobeView
        ? 1.0
        : evaluateWorldAnchoredSurfaceGrain(worldAnchoredPos, unitNormal);
    const float3 texturedAlbedo = material.opticalSurfaceAndEmission.xyz * surfaceGrainTone;

    // Universal material shading: authoritative solar reflected radiance + subtle sky-hemisphere slope
    // contrast + physical Planck thermal blackbody emission (visible on both day & night sides).
    const float hemisphereFill = 0.055 + 0.055 * saturate(unitNormal.y * 0.5 + 0.5);
    const float3 twilightTint = float3(1.0, 0.72, 0.48) * (0.09 * terminatorEnvelope * (1.0 - directSunFactor));
    const float3 reflectedRadiance =
        texturedAlbedo * (hemisphereFill + 1.25 * directSunFactor) +
        texturedAlbedo * twilightTint;

    // On hot molten magma (> 1400 K), modulate Planck blackbody radiance by physical wave-slope directional
    // contrast and world-anchored cooling-skin mottling so rolling magma swells stay vivid orange-gold instead
    // of clipping uniformly to flat cream-white under Reinhard tone mapping.
    const float magmaSlopeContrast = isOrbitalGlobeView
        ? 1.0
        : (0.68 + 0.48 * saturate(dot(unitNormal, sunDirection) * 0.5 + 0.5) + 0.14 * (surfaceGrainTone - 1.0));
    const float magmaExposureScale = isOrbitalGlobeView ? 1.0 : 0.48;
    const float3 thermalEmissionRadiance =
        computePhysicalBlackbodyLinearColor(surfaceTemperatureKelvin) *
        material.opticalSurfaceAndEmission.w * magmaExposureScale * magmaSlopeContrast;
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
