// Cohesive physical surface & orbital shader: Kasten-Young (1989) directional solar + 3-lobe hemisphere
// sky fill + sunlit ground bounce, 4-cascade rotated Poisson PCF cast shadows (Zhang et al. 2006;
// Reeves et al. 1987), Nyquist-filtered rock micro-normal relief, Schlick (1994) grazing Fresnel sheen,
// Planck (1901) thermal blackbody emission, Orbital Lit/Unlit + 2:1 Flat Map, and Troy Sobotka AgX (16.5 EV) tone mapping (572 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

struct WorldFragmentUniforms {
    float4 viewFlags;            // x = isOrbitalGlobe [0/1], y = isSurfaceHorizon [0/1], z = domain3ClipHalfSpanMeters, w = atmosphericLightingWeight [0..1]
    float4 shadingDirection;     // xyz = normalized sun direction (ENU on surface, ECEF in orbit), w = sunElevationSine
    float4 horizonClipCenter;    // xy = (-remEast3, -remNorth3) center of translated D3 footprint
    float4 grainOriginMeters;    // xy = wrapped anchor world (east, north) m for locked per-voxel grain
    float4 cameraPositionMeters; // xyz = active camera position (m), w = AgX exposure
    float4 sunDirectRadiance;    // rgb = Kasten-Young direct solar irradiance
    float4 skyAmbientRadiance;   // rgb = zenith hemisphere sky fill
    float4 skySideRadiance;      // rgb = sunward horizon sky fill
    float4 skyAntiRadiance;      // rgb = anti-solar horizon sky fill
    float4 groundBounceRadiance; // rgb = sunlit ground bounce
    float4 orbitalAnchorAndUnlit;// xyz = landed anchor unit ECEF, w = orbitalUnlitEnabled [0/1]
    float4 orbitalFlatParams;    // x = isFlatMap [0/1], y = centerEastLonRad, z = centerLatRad, w = flatZoom
};

struct ShadowFragmentUniforms {
    float4x4 lightViewProjectionMatrices[4];
    float4 cascadeSplitsMeters;
    float4 cascadeDepthBiases;
    float4 shadowParams; // x = texelSize, y = unused, z = active [0/1], w = reserved
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<WorldFragmentUniforms> worldFragmentUniforms : register(b0, space3);
ConstantBuffer<ShadowFragmentUniforms> shadowFragmentUniforms : register(b1, space3);
Sampler2D shadowMap0 : register(t0, space2) : register(s0, space2);
Sampler2D shadowMap1 : register(t1, space2) : register(s1, space2);
Sampler2D shadowMap2 : register(t2, space2) : register(s2, space2);
Sampler2D shadowMap3 : register(t3, space2) : register(s3, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t4, space2);
#else
ConstantBuffer<WorldFragmentUniforms> worldFragmentUniforms;
ConstantBuffer<ShadowFragmentUniforms> shadowFragmentUniforms;
Sampler2D shadowMap0;
Sampler2D shadowMap1;
Sampler2D shadowMap2;
Sampler2D shadowMap3;
StructuredBuffer<GpuMaterialParameters> materialTable;
#endif

static const float kPi = 3.14159265358979323846;
static const float kInvPi = 0.31830988618379067154;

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
    float4 vertexMaterialColorAndEmissivity : TEXCOORD8;
};

// Deterministic world-anchored 3D lattice hash & analytic-gradient value noise (faded via fwidth
// before Nyquist aliasing) for per-voxel grain and rock micro-normal relief without inventing matter.
float hash3ToUnit(float3 p) {
    float3 q = frac(p * float3(0.1031, 0.1030, 0.0973));
    q += dot(q, q.yxz + 33.33);
    return frac((q.x + q.y) * q.z);
}

// Returns float3(value, dValue/dx, dValue/dy) using exact Hermite derivatives with zero extra hashes.
float3 valueNoise2DWithGrad(float2 p) {
    const float2 i = floor(p);
    const float2 f = frac(p);
    const float2 u = f * f * (3.0 - 2.0 * f);
    const float2 du = 6.0 * f * (1.0 - f);
    const float a = hash3ToUnit(float3(i.x, 0.0, i.y));
    const float b = hash3ToUnit(float3(i.x + 1.0, 0.0, i.y));
    const float c = hash3ToUnit(float3(i.x, 0.0, i.y + 1.0));
    const float d = hash3ToUnit(float3(i.x + 1.0, 0.0, i.y + 1.0));
    const float k0 = b - a;
    const float k1 = c - a;
    const float k2 = a - b - c + d;
    const float val = a + k0 * u.x + k1 * u.y + k2 * u.x * u.y;
    const float2 grad = du * float2(k0 + k2 * u.y, k1 + k2 * u.x);
    return float3(val, grad.x, grad.y);
}

// 37-degree rotation matrix and its transpose break axis-aligned grid artifacts across octaves.
float2 rotateOctave(float2 p) {
    return float2(0.7986355 * p.x - 0.6018150 * p.y, 0.6018150 * p.x + 0.7986355 * p.y);
}

float2 rotateOctaveTranspose(float2 g) {
    return float2(0.7986355 * g.x + 0.6018150 * g.y, -0.6018150 * g.x + 0.7986355 * g.y);
}

float evaluateWorldAnchoredSurfaceGrain(
    float3 worldPosMeters,
    float3 unitNormal,
    out float organicMacroOut,
    out float2 microSlopeXZOut
) {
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

    // 2. Rotated multi-scale Nyquist-filtered organic rock mottling & micro-slope gradients (1.3 m, 7.5 m, 42 m).
    const float2 xz = worldPosMeters.xz;
    const float fp1m = max(fwidth(xz.x), fwidth(xz.y));
    float macroAccum = 0.5;
    float2 microSlope = float2(0.0, 0.0);

    const float2 p1 = rotateOctave(xz * 0.77 + float2(3.1, 7.4));
    const float fpA = fp1m * 0.77;
    if (fpA < 0.80) {
        const float wA = 1.0 - smoothstep(0.18, 0.80, fpA);
        const float3 nA = valueNoise2DWithGrad(p1);
        tone += (nA.x - 0.5) * 0.14 * wA;
        macroAccum += (nA.x - 0.5) * 0.35 * wA;
        microSlope += rotateOctaveTranspose(nA.yz) * (0.28 * wA);
    }
    const float2 p2 = rotateOctave(rotateOctave(xz * 0.133 + float2(17.3, 9.1)));
    const float fpB = fp1m * 0.133;
    if (fpB < 0.80) {
        const float wB = 1.0 - smoothstep(0.18, 0.80, fpB);
        const float3 nB = valueNoise2DWithGrad(p2);
        tone += (nB.x - 0.5) * 0.16 * wB;
        macroAccum += (nB.x - 0.5) * 0.55 * wB;
        microSlope += rotateOctaveTranspose(rotateOctaveTranspose(nB.yz)) * (0.24 * wB);
    }
    const float2 p3 = rotateOctave(rotateOctave(rotateOctave(xz * 0.024 + float2(43.7, 29.4))));
    const float fpC = fp1m * 0.024;
    if (fpC < 0.80) {
        const float wC = 1.0 - smoothstep(0.18, 0.80, fpC);
        const float3 nC = valueNoise2DWithGrad(p3);
        tone += (nC.x - 0.5) * 0.14 * wC;
        macroAccum += (nC.x - 0.5) * 0.45 * wC;
        microSlope += rotateOctaveTranspose(rotateOctaveTranspose(rotateOctaveTranspose(nC.yz))) * (0.18 * wC);
    }
    organicMacroOut = saturate(macroAccum);
    microSlopeXZOut = microSlope;
    return clamp(tone, 0.62, 1.38);
}

// 4-tap rotated Poisson PCF shadow cascade lookup (Reeves et al. 1987; Zhang et al. 2006).
float sampleShadowCascade(Sampler2D shadowTex, float4 lightClip, float texelSize, float depthBias) {
    const float3 ndc = lightClip.xyz / max(abs(lightClip.w), 1.0e-6);
    const float2 uv = float2(ndc.x * 0.5 + 0.5, 0.5 - ndc.y * 0.5);
    if (uv.x < 0.002 || uv.x > 0.998 || uv.y < 0.002 || uv.y > 0.998 || ndc.z <= 0.0 || ndc.z >= 1.0) {
        return 1.0;
    }
    static const float2 kPoissonOffsets[4] = {
        float2(-0.75, -0.35),
        float2( 0.35, -0.75),
        float2( 0.75,  0.35),
        float2(-0.35,  0.75),
    };
    float lit = 0.0;
    [unroll]
    for (int i = 0; i < 4; ++i) {
        const float shadowDepth = shadowTex.SampleLevel(uv + kPoissonOffsets[i] * (texelSize * 1.15), 0.0).r;
        // Standard ortho depth [0..1]: smaller z is closer to the Sun.
        lit += (ndc.z <= shadowDepth + depthBias) ? 1.0 : 0.0;
    }
    return lit * 0.25;
}

float evaluateSunShadow(float3 surfaceLocalPos, float3 geometricNormal, float3 sunDirection, float viewRangeMeters) {
    if (shadowFragmentUniforms.shadowParams.z < 0.5 || worldFragmentUniforms.shadingDirection.w <= -0.016) {
        return 1.0;
    }
    const float ndlRaw = saturate(dot(geometricNormal, sunDirection));
    const float slopeScale = 1.0 - 0.55 * ndlRaw;
    const float normalBias = clamp(0.06 + viewRangeMeters * 0.0014, 0.06, 18.0) * slopeScale;
    const float4 p4 = float4(surfaceLocalPos + geometricNormal * normalBias, 1.0);

    const float texel = shadowFragmentUniforms.shadowParams.x;
    const float s0 = shadowFragmentUniforms.cascadeSplitsMeters.x;
    const float s1 = shadowFragmentUniforms.cascadeSplitsMeters.y;
    const float s2 = shadowFragmentUniforms.cascadeSplitsMeters.z;
    const float s3 = shadowFragmentUniforms.cascadeSplitsMeters.w;

    if (viewRangeMeters < s0) {
        float a = sampleShadowCascade(
            shadowMap0, mul(shadowFragmentUniforms.lightViewProjectionMatrices[0], p4),
            texel, shadowFragmentUniforms.cascadeDepthBiases.x
        );
        const float blend = smoothstep(s0 * 0.88, s0, viewRangeMeters);
        if (blend > 0.001) {
            const float b = sampleShadowCascade(
                shadowMap1, mul(shadowFragmentUniforms.lightViewProjectionMatrices[1], p4),
                texel, shadowFragmentUniforms.cascadeDepthBiases.y
            );
            a = lerp(a, b, blend);
        }
        return a;
    } else if (viewRangeMeters < s1) {
        float a = sampleShadowCascade(
            shadowMap1, mul(shadowFragmentUniforms.lightViewProjectionMatrices[1], p4),
            texel, shadowFragmentUniforms.cascadeDepthBiases.y
        );
        const float blend = smoothstep(s1 * 0.88, s1, viewRangeMeters);
        if (blend > 0.001) {
            const float b = sampleShadowCascade(
                shadowMap2, mul(shadowFragmentUniforms.lightViewProjectionMatrices[2], p4),
                texel, shadowFragmentUniforms.cascadeDepthBiases.z
            );
            a = lerp(a, b, blend);
        }
        return a;
    } else if (viewRangeMeters < s2) {
        float a = sampleShadowCascade(
            shadowMap2, mul(shadowFragmentUniforms.lightViewProjectionMatrices[2], p4),
            texel, shadowFragmentUniforms.cascadeDepthBiases.z
        );
        const float blend = smoothstep(s2 * 0.88, s2, viewRangeMeters);
        if (blend > 0.001) {
            const float b = sampleShadowCascade(
                shadowMap3, mul(shadowFragmentUniforms.lightViewProjectionMatrices[3], p4),
                texel, shadowFragmentUniforms.cascadeDepthBiases.w
            );
            a = lerp(a, b, blend);
        }
        return a;
    } else if (viewRangeMeters < s3) {
        const float a = sampleShadowCascade(
            shadowMap3, mul(shadowFragmentUniforms.lightViewProjectionMatrices[3], p4),
            texel, shadowFragmentUniforms.cascadeDepthBiases.w
        );
        return lerp(a, 1.0, smoothstep(s3 * 0.88, s3, viewRangeMeters));
    }
    return 1.0;
}

// Physical 3-lobe hemisphere sky fill + sunlit ground bounce + shadowed direct sunlight (original DeRivean Atmosphere.slang).
float3 evaluateAtmosphericSurfaceLight(
    float3 shadingNormal,
    float3 sunDirection,
    float openOcclusion,
    float shadowLit,
    out float directSunDotOut
) {
    const float ndl = max(dot(shadingNormal, sunDirection), 0.0);
    directSunDotOut = ndl;
    const float sunHorizLen = length(sunDirection.xz);
    const float2 sunXZ = (sunHorizLen > 1.0e-4) ? (sunDirection.xz / sunHorizLen) : float2(1.0, 0.0);
    const float sideWeight = dot(shadingNormal.xz, sunXZ) * 0.5 + 0.5;
    const float3 horizonSky = lerp(
        worldFragmentUniforms.skyAntiRadiance.xyz,
        worldFragmentUniforms.skySideRadiance.xyz,
        sideWeight
    );
    const float3 skyHemisphere = lerp(
        horizonSky,
        worldFragmentUniforms.skyAmbientRadiance.xyz,
        smoothstep(0.0, 0.85, max(shadingNormal.y, 0.0))
    );
    const float upFactor = saturate(shadingNormal.y * 0.5 + 0.5);
    const float3 ambient =
        (skyHemisphere * upFactor + worldFragmentUniforms.groundBounceRadiance.xyz * (1.0 - upFactor)) * openOcclusion;
    const float3 direct = worldFragmentUniforms.sunDirectRadiance.xyz * (ndl * shadowLit);
    return ambient + direct;
}

// Unified spherical-planet solar irradiance for OrbitalGlobe & high-altitude space flight so landing
// onto any latitude/longitude produces continuous brightness without exposure jumps.
float3 evaluateOrbitalGlobeLight(
    float3 radialNormal,
    float3 slopedNormal,
    float3 sunDirection,
    float openOcclusion,
    bool unlitMode,
    out float exposureOut
) {
    if (unlitMode) {
        // Cartographic NW topographic hillshade across the entire 360-degree planet (matching original GlobeMesh.frag).
        const float3 poleY = float3(0.0, 1.0, 0.0);
        float3 eastCand = cross(poleY, radialNormal);
        const float eastLen = length(eastCand);
        const float3 locEast = (eastLen > 1.0e-4) ? (eastCand / eastLen) : float3(1.0, 0.0, 0.0);
        const float3 locNorth = normalize(cross(radialNormal, locEast));
        const float3 nwKey = normalize(radialNormal * 0.72 + locNorth * 0.48 - locEast * 0.48);
        const float reliefHill = max(dot(slopedNormal, nwKey), 0.0);
        exposureOut = 0.94;
        return float3(1.0, 1.0, 1.0) * (1.50 + 1.85 * reliefHill);
    }

    const float sunY = clamp(dot(radialNormal, sunDirection), -1.0, 1.0);
    const float slopeSun = max(dot(slopedNormal, sunDirection), 0.0);
    const float discGate = smoothstep(-0.016, 0.008, sunY);
    const float airMass = min(1.0 / max(max(sunY, 0.0) + 0.045, 0.045), 22.0);
    const float3 tau = float3(0.090, 0.148, 0.265);
    const float3 sunDirect = exp(-tau * airMass) * (4.60 * discGate);
    const float dayWeight = smoothstep(-0.04, 0.14, sunY);
    const float twilightWeight = smoothstep(-0.22, -0.05, sunY) * (1.0 - smoothstep(-0.02, 0.09, sunY));
    const float3 skyAmbient =
        float3(0.036, 0.048, 0.072) +
        float3(0.30, 0.48, 0.80) * (0.68 * dayWeight) +
        float3(0.12, 0.15, 0.28) * (0.45 * twilightWeight);
    const float3 twilightGlow = float3(0.65, 0.18, 0.04) * (0.35 * twilightWeight);
    exposureOut = lerp(1.48, 0.94, dayWeight);
    return skyAmbient * openOcclusion + twilightGlow + sunDirect * slopeSun;
}

// Planck spectral radiance B_lambda(wavelengthMeters, temperatureKelvin) exposed at 1800 K (Planck 1901).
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

// Exact AgX (16.5 EV) hue-preserving tone mapping (Troy Sobotka / Blender 4.x, matching original DeRivean Common.slang).
float3 agxDefaultContrastApprox(float3 x) {
    const float3 x2 = x * x;
    const float3 x4 = x2 * x2;
    return 15.5 * x4 * x2 - 40.14 * x4 * x + 31.96 * x4 - 6.868 * x2 * x + 0.4298 * x2 + 0.1191 * x - 0.00232;
}

float3 agxToneMap(float3 linearColor, float exposure) {
    const float3x3 srgbToRec2020 = float3x3(
        0.6274, 0.3293, 0.0433,
        0.0691, 0.9195, 0.0113,
        0.0164, 0.0880, 0.8956
    );
    const float3x3 rec2020ToSrgb = float3x3(
        1.6605, -0.5876, -0.0728,
        -0.1246, 1.1329, -0.0083,
        -0.0182, -0.1006, 1.1187
    );
    const float3x3 agxInset = float3x3(
        0.856627153315983, 0.0951212405381588, 0.0482516061458583,
        0.137318972929847, 0.761241990602591,  0.101439036467562,
        0.11189821299995,  0.0767994186031903, 0.811302368396859
    );
    const float3x3 agxOutset = float3x3(
        1.1271005818144368, -0.11060664309660323, -0.016493938717834573,
        -0.1413297634984383, 1.157823702216272,   -0.016493938717834257,
        -0.14132976349843826, -0.11060664309660294, 1.2519364065950405
    );
    const float minEv = -12.47393;
    const float maxEv = 4.026069;

    float3 c = max(linearColor * exposure, float3(0.0, 0.0, 0.0));
    c = mul(srgbToRec2020, c);
    c = mul(agxInset, c);
    c = max(c, float3(1.0e-10, 1.0e-10, 1.0e-10));
    c = log2(c);
    c = saturate((c - minEv) / (maxEv - minEv));
    c = agxDefaultContrastApprox(c);
    c = mul(agxOutset, c);
    c = pow(max(c, float3(0.0, 0.0, 0.0)), float3(2.2, 2.2, 2.2));
    c = mul(rec2020ToSrgb, c);
    return saturate(c);
}

float3 linearToSrgb(float3 c) {
    const float3 lo = c * 12.92;
    const float3 hi = 1.055 * pow(max(c, float3(0.0, 0.0, 0.0)), float3(1.0 / 2.4, 1.0 / 2.4, 1.0 / 2.4)) - 0.055;
    return select(c <= 0.0031308, lo, hi);
}

[shader("fragment")]
float4 fsMain(VertexOutput input) : SV_Target {
    const bool isOrbitalGlobeView = (worldFragmentUniforms.viewFlags.x > 0.5);
    const bool isSurfaceHorizonPass = (worldFragmentUniforms.viewFlags.y > 0.5);
    const bool isOrbitalUnlit = isOrbitalGlobeView && (worldFragmentUniforms.orbitalAnchorAndUnlit.w > 0.5);
    const bool isOrbitalFlatMap = isOrbitalGlobeView && (worldFragmentUniforms.orbitalFlatParams.x > 0.5);
    const float atmosphericWeight = saturate(worldFragmentUniforms.viewFlags.w);
    if (isOrbitalFlatMap) {
        if (abs(input.cellCoordinate.x) > kPi || abs(input.cellCoordinate.y) > kPi * 0.5) {
            discard;
        }
    }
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

    const float3 geometricNormal = normalize(input.normalDirection);
    const float3 sunDirection = normalize(worldFragmentUniforms.shadingDirection.xyz);

    const float borderDistance = min(
        min(input.cellCoordinate.x, 1.0 - input.cellCoordinate.x),
        min(input.cellCoordinate.y, 1.0 - input.cellCoordinate.y)
    );
    const float voxelEdgeFactor = lerp(0.975, 1.0, smoothstep(0.0, 0.04, borderDistance));
    const float edgeFactor = (isSurfaceHorizonPass || isOrbitalGlobeView)
        ? 1.0
        : lerp(voxelEdgeFactor, 1.0, clamp(input.smoothSurfaceFactor, 0.0, 1.0));

    // World-anchored per-voxel grain and Nyquist-filtered rock micro-normal relief (never applied on orbital globe).
    const float3 worldAnchoredPos = input.surfaceLocalPosition + float3(
        worldFragmentUniforms.grainOriginMeters.x,
        0.0,
        -worldFragmentUniforms.grainOriginMeters.y
    );
    float organicMacroNoise = 0.5;
    float2 microSlopeXZ = float2(0.0, 0.0);
    const float surfaceGrainTone = isOrbitalGlobeView
        ? 1.0
        : evaluateWorldAnchoredSurfaceGrain(worldAnchoredPos, geometricNormal, organicMacroNoise, microSlopeXZ);
    const float3 baseAlbedo = isOrbitalGlobeView
        ? input.vertexMaterialColorAndEmissivity.xyz
        : material.opticalSurfaceAndEmission.xyz;
    const float materialEmissivity = isOrbitalGlobeView
        ? input.vertexMaterialColorAndEmissivity.w
        : material.opticalSurfaceAndEmission.w;
    const float3 texturedAlbedo = baseAlbedo * surfaceGrainTone;

    // Physical Planck blackbody thermal emission (visible on both day & night sides).
    const float3 rawBlackbody =
        computePhysicalBlackbodyLinearColor(surfaceTemperatureKelvin) * materialEmissivity;
    const bool isHotMagma = (!isOrbitalGlobeView && rawBlackbody.x > 1.0e-5);

    // Perturb shading normal slightly with Nyquist-filtered rock micro-relief on cool solid terrain.
    const float bumpWeight = isHotMagma ? 0.02 : (0.22 * atmosphericWeight);
    const float3 shadingNormal = normalize(
        geometricNormal + float3(-microSlopeXZ.x, 0.0, -microSlopeXZ.y) * bumpWeight
    );

    const float openOcclusion = saturate(input.ambientOcclusionFactor);
    const float3 cameraOffset = worldFragmentUniforms.cameraPositionMeters.xyz - input.surfaceLocalPosition;
    const float viewRangeMeters = length(cameraOffset);
    const float3 viewDir = cameraOffset / max(viewRangeMeters, 1.0e-4);

    float exposure = worldFragmentUniforms.cameraPositionMeters.w;
    float3 reflectedRadiance = float3(0.0, 0.0, 0.0);

    if (isOrbitalGlobeView || atmosphericWeight < 0.001) {
        float orbitalExposure = 0.94;
        const float3 radialNormal = isOrbitalGlobeView ? normalize(input.surfaceLocalPosition) : geometricNormal;
        const float3 orbitalLight = evaluateOrbitalGlobeLight(
            radialNormal, geometricNormal, sunDirection, openOcclusion, isOrbitalUnlit, orbitalExposure
        );
        reflectedRadiance = texturedAlbedo * orbitalLight * kInvPi;
        exposure = orbitalExposure;
    } else {
        const float shadowLit = evaluateSunShadow(
            input.surfaceLocalPosition, geometricNormal, sunDirection, viewRangeMeters
        );
        float directSunDot = 0.0;
        const float3 surfaceLight = evaluateAtmosphericSurfaceLight(
            shadingNormal, sunDirection, openOcclusion, shadowLit, directSunDot
        );
        // Subtle physically based dielectric grazing Fresnel & rough rock sheen (Schlick 1994).
        const float3 halfVec = normalize(sunDirection + viewDir);
        const float ndh = saturate(dot(shadingNormal, halfVec));
        const float vdh = saturate(dot(viewDir, halfVec));
        const float fresnel = 0.04 + 0.96 * pow(1.0 - vdh, 5.0);
        const float roughness = isHotMagma ? 0.35 : 0.78;
        const float shininess = lerp(42.0, 8.0, roughness);
        const float specNorm = (shininess + 2.0) * 0.125;
        const float3 specular =
            worldFragmentUniforms.sunDirectRadiance.xyz *
            (fresnel * pow(ndh, shininess) * specNorm * 0.16 * directSunDot * shadowLit);

        const float3 surfaceRadiance = texturedAlbedo * surfaceLight * kInvPi + specular;
        if (atmosphericWeight < 0.999) {
            float orbitalExposure = 0.94;
            const float3 orbitalLight = evaluateOrbitalGlobeLight(
                geometricNormal, geometricNormal, sunDirection, openOcclusion, false, orbitalExposure
            );
            const float3 orbitalRadiance = texturedAlbedo * orbitalLight * kInvPi;
            reflectedRadiance = lerp(orbitalRadiance, surfaceRadiance, atmosphericWeight);
            exposure = lerp(orbitalExposure, exposure, atmosphericWeight);
        } else {
            reflectedRadiance = surfaceRadiance;
        }
    }

    float3 thermalEmissionRadiance = rawBlackbody;
    if (isHotMagma) {
        const float3 chromaticity = rawBlackbody / max(rawBlackbody.x, 1.0e-5);
        // Log-exposed thermal emission calibrated for AgX 16.5 EV headroom: cherry-red -> orange -> incandescent gold.
        const float exposedIntensity = log(1.0 + rawBlackbody.x * 0.32) * 1.35;
        const float skinContrast = lerp(0.30, 1.35, smoothstep(0.18, 0.82, organicMacroNoise));
        const float slopeContrast = 0.60 + 0.65 * saturate(dot(geometricNormal, sunDirection) * 0.5 + 0.5);
        const float voxelMagmaMod = clamp(1.0 + (surfaceGrainTone - 1.0) * 1.45, 0.55, 1.45);
        const float moltenColorShift = clamp(skinContrast * slopeContrast * voxelMagmaMod, 0.20, 2.4);
        const float3 magmaHue = float3(
            chromaticity.x,
            chromaticity.y * lerp(0.42, 1.15, saturate(moltenColorShift * 0.7)),
            chromaticity.z * lerp(0.12, 0.85, saturate(moltenColorShift * 0.6))
        );
        thermalEmissionRadiance = magmaHue * exposedIntensity * moltenColorShift;
    }

    const float3 hdrRadiance = (reflectedRadiance + thermalEmissionRadiance) * edgeFactor;
    float3 linearColor = agxToneMap(hdrRadiance, exposure);

    if (isOrbitalGlobeView) {
        // Subtle 30-degree cartographic graticule + crisp border on 2:1 Flat Map.
        if (isOrbitalFlatMap) {
            const float lonDeg = degrees(input.cellCoordinate.x + worldFragmentUniforms.orbitalFlatParams.y);
            const float latDeg = degrees(input.cellCoordinate.y);
            const float fwLon = max(fwidth(lonDeg), 0.12);
            const float fwLat = max(fwidth(latDeg), 0.12);
            const float dLon = abs(frac(lonDeg / 30.0 + 0.5) - 0.5) * 30.0;
            const float dLat = abs(frac(latDeg / 30.0 + 0.5) - 0.5) * 30.0;
            const float gridLine = max(1.0 - smoothstep(0.0, fwLon * 1.1, dLon), 1.0 - smoothstep(0.0, fwLat * 1.1, dLat));
            linearColor = lerp(linearColor, float3(0.45, 0.58, 0.72), gridLine * 0.14);
        }

        // Anti-aliased cyan landing site ring (works identically on 3D Globe and 2:1 Flat Map).
        const float3 unitDir = normalize(input.surfaceLocalPosition);
        const float3 landedDir = normalize(worldFragmentUniforms.orbitalAnchorAndUnlit.xyz);
        const float angDist = acos(clamp(dot(unitDir, landedDir), -1.0, 1.0));
        const float zoomScale = isOrbitalFlatMap ? max(worldFragmentUniforms.orbitalFlatParams.w, 1.0) : 1.0;
        const float ringRadius = 0.015 / sqrt(zoomScale);
        const float ringWidth = max(fwidth(angDist) * 1.35, 0.0022 / sqrt(zoomScale));
        const float ringMask = 1.0 - smoothstep(ringWidth * 0.5, ringWidth * 1.6, abs(angDist - ringRadius));
        const float dotMask = 1.0 - smoothstep(ringWidth * 0.4, ringWidth * 1.2, angDist);
        linearColor = lerp(linearColor, float3(0.15, 0.95, 1.0), saturate(max(ringMask, dotMask * 0.85)));
    }

    return float4(linearToSrgb(linearColor), 1.0);
}
