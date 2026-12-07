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

// 37-degree rotation matrix breaks axis-aligned grid artifacts across multi-scale noise octaves.
float2 rotateOctave(float2 p) {
    return float2(0.7986355 * p.x - 0.6018150 * p.y, 0.6018150 * p.x + 0.7986355 * p.y);
}

float evaluateWorldAnchoredSurfaceGrain(float3 worldPosMeters, float3 unitNormal, out float organicMacroOut) {
    // 1. Per-voxel 0.125 m lattice tone + subtle bevel seam + sub-voxel mineral specks (original DeRivean trick).
    const float3 voxelCell = worldPosMeters * 8.0;
    const float voxelFootprint = max(max(fwidth(voxelCell.x), fwidth(voxelCell.y)), fwidth(voxelCell.z));
    float tone = 1.0;
    if (voxelFootprint < 0.70) {
        const float3 cube = floor(voxelCell);
        const float own = hash3ToUnit(cube - 2048.0 * floor(cube / 2048.0));
        const float3 f = frac(voxelCell);
        const float3 within = min(f, 1.0 - f) + abs(unitNormal);
        const float seam = smoothstep(0.02, 0.11, min(min(within.x, within.y), within.z));
        const float voxelFade = 1.0 - smoothstep(0.16, 0.70, voxelFootprint);
        tone += voxelFade * ((own - 0.5) * 0.22 - (1.0 - seam) * 0.06);
    }
    if (voxelFootprint < 0.15) {
        const float3 c4 = floor(voxelCell * 4.0);
        const float coarse = hash3ToUnit(c4 - 4096.0 * floor(c4 / 4096.0));
        const float specks = (coarse - 0.5) * 0.65 + step(0.92, coarse) * 0.45 - step(coarse, 0.08) * 0.45;
        tone += specks * (1.0 - smoothstep(0.04, 0.15, voxelFootprint)) * 0.14;
    }

    // 2. Rotated multi-scale Nyquist-filtered organic mottling (1.3 m, 7.5 m, 42 m — zero axis-aligned grid squares).
    const float2 xz = worldPosMeters.xz;
    const float fp1m = max(fwidth(xz.x), fwidth(xz.y));
    float macroAccum = 0.5;
    float macroWeight = 0.0;

    const float2 p1 = rotateOctave(xz * 0.77 + float2(3.1, 7.4));
    const float fpA = fp1m * 0.77;
    if (fpA < 0.80) {
        const float wA = 1.0 - smoothstep(0.18, 0.80, fpA);
        const float nA = valueNoise2D(p1);
        tone += (nA - 0.5) * 0.14 * wA;
        macroAccum += (nA - 0.5) * 0.35 * wA;
        macroWeight += 0.35 * wA;
    }
    const float2 p2 = rotateOctave(rotateOctave(xz * 0.133 + float2(17.3, 9.1)));
    const float fpB = fp1m * 0.133;
    if (fpB < 0.80) {
        const float wB = 1.0 - smoothstep(0.18, 0.80, fpB);
        const float nB = valueNoise2D(p2);
        tone += (nB - 0.5) * 0.16 * wB;
        macroAccum += (nB - 0.5) * 0.55 * wB;
        macroWeight += 0.55 * wB;
    }
    const float2 p3 = rotateOctave(rotateOctave(rotateOctave(xz * 0.024 + float2(43.7, 29.4))));
    const float fpC = fp1m * 0.024;
    if (fpC < 0.80) {
        const float wC = 1.0 - smoothstep(0.18, 0.80, fpC);
        const float nC = valueNoise2D(p3);
        tone += (nC - 0.5) * 0.14 * wC;
        macroAccum += (nC - 0.5) * 0.45 * wC;
        macroWeight += 0.45 * wC;
    }
    organicMacroOut = saturate(macroAccum);
    return clamp(tone, 0.62, 1.38);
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

    // World-anchored per-voxel grain and rotated organic rock/crust mottling (never applied on orbital globe).
    const float3 worldAnchoredPos = input.surfaceLocalPosition + float3(
        worldFragmentUniforms.grainOriginMeters.x,
        0.0,
        -worldFragmentUniforms.grainOriginMeters.y
    );
    float organicMacroNoise = 0.5;
    const float surfaceGrainTone = isOrbitalGlobeView
        ? 1.0
        : evaluateWorldAnchoredSurfaceGrain(worldAnchoredPos, unitNormal, organicMacroNoise);
    const float3 texturedAlbedo = material.opticalSurfaceAndEmission.xyz * surfaceGrainTone;

    // Universal material shading: authoritative solar reflected radiance + subtle sky-hemisphere slope
    // contrast + physical Planck thermal blackbody emission (visible on both day & night sides).
    // On the orbital globe, unitNormal is ECEF (y = sin(lat)) rather than local-up ENU, so use radial up = 1.0
    // on the globe to eliminate hemisphere darkening and brightness jumps when landing on the surface.
    const float localUpAlignment = isOrbitalGlobeView ? 1.0 : saturate(unitNormal.y * 0.5 + 0.5);
    const float hemisphereFill = 0.055 + 0.055 * localUpAlignment;
    const float3 twilightTint = float3(1.0, 0.72, 0.48) * (0.09 * terminatorEnvelope * (1.0 - directSunFactor));
    const float3 reflectedRadiance =
        texturedAlbedo * (hemisphereFill + 1.25 * directSunFactor) +
        texturedAlbedo * twilightTint;

    // Physical Planck blackbody radiance: on surface view, log-compress extreme >2000 K intensity so
    // Reinhard never washes magma out to flat beige-cream, keeping fiery orange-gold swells, cooling
    // thermal skin veins, and per-voxel grain clearly legible at 2000..2500 K.
    const float3 rawBlackbody =
        computePhysicalBlackbodyLinearColor(surfaceTemperatureKelvin) * material.opticalSurfaceAndEmission.w;
    float3 thermalEmissionRadiance = rawBlackbody;
    if (!isOrbitalGlobeView && rawBlackbody.x > 1.0e-5) {
        const float3 chromaticity = rawBlackbody / max(rawBlackbody.x, 1.0e-5);
        // Log exposure keeps 1300 K cherry-red, 1700 K molten orange, 2300 K vivid golden-orange without clipping.
        const float exposedIntensity = log(1.0 + rawBlackbody.x * 0.28) * 0.95;
        // Cooling skin veins + wave-slope directional relief + strong per-voxel grain on molten surface.
        const float skinContrast = lerp(0.32, 1.32, smoothstep(0.18, 0.82, organicMacroNoise));
        const float slopeContrast = 0.55 + 0.75 * saturate(dot(unitNormal, sunDirection) * 0.5 + 0.5);
        const float voxelMagmaMod = clamp(1.0 + (surfaceGrainTone - 1.0) * 1.45, 0.55, 1.45);
        const float moltenColorShift = clamp(skinContrast * slopeContrast * voxelMagmaMod, 0.20, 2.2);
        // Shift cooler magma skin veins deeper red-orange (physical Wien shift) while crests glow bright gold.
        const float3 magmaHue = float3(
            chromaticity.x,
            chromaticity.y * lerp(0.45, 1.15, saturate(moltenColorShift * 0.7)),
            chromaticity.z * lerp(0.15, 0.85, saturate(moltenColorShift * 0.6))
        );
        thermalEmissionRadiance = magmaHue * exposedIntensity * moltenColorShift;
    }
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
