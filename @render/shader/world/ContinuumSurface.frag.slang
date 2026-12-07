// Cohesive physical surface & orbital shader: unified Kasten-Young (1989) + Bennett (1982) +
// Rayleigh/Mie/Chappuis-Ozone directional solar & hemisphere sky fill + sunlit ground bounce,
// 4-cascade rotated Poisson PCF cast shadows (Zhang et al. 2006; Reeves et al. 1987), Nyquist-filtered
// rock micro-normal relief, Schlick (1994) grazing Fresnel sheen, Planck (1901) + Wyman, Sloan &
// Shirley (2013) CIE 1931 380-780 nm blackbody emission, submerged underside Snell-window & Beer-Lambert
// fluid attenuation (Pope & Fry 1997), Orbital Lit/Unlit + 2:1 Flat Map, and Troy Sobotka AgX (16.5 EV)
// tone mapping, and GPU-only Orbital Diagnostic Map Overlays (#97) (952 lines).
#include "simulation/PhaseEquilibriumCommon.slang"
#include "world/ScientificColormapCommon.slang"

struct WorldFragmentUniforms {
    float4 viewFlags;            // x = isOrbitalGlobe [0/1], y = isSurfaceHorizon [0/1], z = domain3ClipHalfSpanMeters, w = atmosphericLightingWeight [0..1]
    float4 shadingDirection;     // xyz = normalized sun direction (ENU on surface, ECEF in orbit), w = sunElevationSine
    float4 horizonClipCenter;    // xy = (-remEast3, -remNorth3) center of translated D3 footprint
    float4 grainOriginMeters;    // xy = wrapped anchor world (east, north) m for locked per-voxel grain
    float4 cameraPositionMeters; // xyz = active camera position (m), w = AgX exposure
    float4 sunDirectRadiance;    // rgb = Beer-Lambert direct solar irradiance, w = surfaceAtmosphericOpticalDepthScale (P / 101,325 Pa)
    float4 skyAmbientRadiance;   // rgb = zenith hemisphere sky fill, w = cameraSubmergenceDepthMeters (#127)
    float4 skySideRadiance;      // rgb = sunward horizon sky fill, w = submergedFluidMaterialIndex (#127)
    float4 skyAntiRadiance;      // rgb = anti-solar horizon sky fill, w = submergedFluidTemperatureKelvin (#127)
    float4 groundBounceRadiance; // rgb = sunlit ground bounce, w = authoritative solarIrradianceScale (#126)
    float4 orbitalAnchorAndUnlit;// xyz = landed anchor unit ECEF, w = orbitalUnlitEnabled [0/1]
    float4 orbitalFlatParams;    // x = isFlatMap [0/1], y = centerEastLonRad, z = centerLatRad, w = flatZoom
    float4 orbitalDiagnosticParameters; // x = orbitalDiagnosticOverlayMode [0..9]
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
// Filter radius scale (1.15 texels) matches kShadowPcfDepthBiasTexelFactor in ShadowCascadeBuilder.cpp
// (max radial sample offset = 1.15 * sqrt(0.75^2 + 0.35^2) = 0.9518 texels).
static const float kShadowPcfFilterScaleTexels = 1.15;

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
        const float shadowDepth = shadowTex.SampleLevel(uv + kPoissonOffsets[i] * (texelSize * kShadowPcfFilterScaleTexels), 0.0).r;
        // Standard ortho depth [0..1]: smaller z is closer to the Sun.
        lit += (ndc.z <= shadowDepth + depthBias) ? 1.0 : 0.0;
    }
    return lit * 0.25;
}

float evaluateSunShadow(float3 surfaceLocalPos, float3 geometricNormal, float3 sunDirection, float viewRangeMeters) {
    if (shadowFragmentUniforms.shadowParams.z < 0.5 || worldFragmentUniforms.shadingDirection.w <= -0.016) {
        return 1.0;
    }
    // Slope-scaled normal offset [m] tied to cascade texel geometry in ShadowCascadeBuilder.cpp:
    //   - Floor 0.0625 m = 0.5 * 0.125 m D0 voxel size (prevents stepped-voxel sidewall self-shadowing).
    //   - Range slope 0.0014 m/m ~= 1.22 * (2.36 * viewRange / 2048) shadow texels across cascade splits.
    //   - Ceiling 17.7 m = 1.25 * 14.16 m Cascade 3 texel width.
    static const float kShadowNormalOffsetMinimumMeters = 0.0625;
    static const float kShadowNormalOffsetPerRangeMeter = 0.0014;
    static const float kShadowNormalOffsetMaximumMeters = 17.7;
    const float ndlRaw = saturate(dot(geometricNormal, sunDirection));
    const float slopeScale = 1.0 - 0.55 * ndlRaw;
    const float normalBias = clamp(
        kShadowNormalOffsetMinimumMeters + viewRangeMeters * kShadowNormalOffsetPerRangeMeter,
        kShadowNormalOffsetMinimumMeters,
        kShadowNormalOffsetMaximumMeters
    ) * slopeScale;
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

// --- Unified atmospheric optical constants (identical to EvaluateSkyLight.cpp) ---
// Physically derived sea-level Rayleigh zenith optical depth (Bruneton & Neyret 2008):
// {5.8e-6, 1.35e-5, 3.31e-5} m^-1 * 8400 m = {0.04872, 0.11340, 0.27804} (dimensionless).
static const float3 kRayleighZenithOpticalDepth = float3(0.04872, 0.11340, 0.27804);
// Clear-atmosphere Mie aerosol zenith optical depth at 550 nm (dimensionless), Angstrom ratios,
// single-scattering albedo, and Henyey-Greenstein asymmetry g (Henyey & Greenstein 1941).
static const float kBaselineAerosolOpticalDepth = 0.024;
static const float3 kAerosolSpectralScaling = float3(0.82, 1.0, 1.24);
static const float3 kAerosolSingleScatteringAlbedo = float3(0.92, 0.90, 0.87);
static const float kAerosolPhaseAsymmetry = 0.72;
// Chappuis-band column ozone zenith optical depth (~300 Dobson Units, dimensionless).
static const float3 kOzoneChappuisOpticalDepth = float3(0.022, 0.036, 0.002);
// Maximum horizon relative optical air mass [dimensionless] at -1 deg apparent elevation (Kasten & Young 1989).
static const float kMaximumOpticalAirMass = 38.0;

// --- Visual exposure & tone-calibration constants (identical to EvaluateSkyLight.cpp) ---
static const float kDirectSolarIrradianceExposureScale = 4.60;
static const float kSkyDomeRadianceExposureScale = 2.85;
static const float kSkyHemisphereIrradianceWeight = 0.52;
static const float3 kNightAirglowRadiance = float3(0.0028, 0.0044, 0.0082);
static const float3 kNightScotopicVisibilityFloor = float3(0.036, 0.048, 0.072);
static const float kAgxMiddayExposure = 0.94;
static const float kAgxNightExposure = 1.48;

// Dimensionless Kasten & Young (1989) relative optical air mass for apparent elevation [radians].
float evaluateKastenYoungOpticalAirMass(float elevationRadians) {
    const float elevationDegrees = max(-1.0, elevationRadians * (180.0 * kInvPi));
    const float denominator =
        sin(max(0.0, elevationDegrees) * (kPi / 180.0)) +
        0.50572 * pow(elevationDegrees + 6.07995, -1.6364);
    return min(kMaximumOpticalAirMass, 1.0 / max(denominator, 1.0e-3));
}

// Bennett (1982) atmospheric horizon refraction [radians] scaled by atmospheric optical-depth scale.
float applyBennettHorizonRefractionRadians(float trueElevationRadians, float atmosphericOpticalDepthScale) {
    if (atmosphericOpticalDepthScale <= 1.0e-6) {
        return trueElevationRadians;
    }
    const float elevationDegrees = trueElevationRadians * (180.0 * kInvPi);
    if (elevationDegrees <= -2.5 || elevationDegrees > 89.5) {
        return trueElevationRadians;
    }
    const float clampedDegrees = max(-0.5, elevationDegrees);
    const float fadeRamp = (elevationDegrees >= -0.5) ? 1.0 : (elevationDegrees + 2.5) * 0.5;
    const float smoothFade = fadeRamp * fadeRamp * (3.0 - 2.0 * fadeRamp);
    const float refractionArcminutes =
        1.0 / tan((clampedDegrees + 7.31 / (clampedDegrees + 4.4)) * (kPi / 180.0));
    const float refractionRadians =
        (refractionArcminutes / 60.0) * (kPi / 180.0) * smoothFade * min(atmosphericOpticalDepthScale, 10.0);
    return min(kPi * 0.5 - 1.0e-5, trueElevationRadians + refractionRadians);
}

// Pressure-gated single + multiple scattering Rayleigh + Mie + Chappuis Ozone hemisphere irradiance
// (zenith 55% + representative horizon 45%) with pressure-scaled optical depths passed from the caller
// so Rayleigh, Mie, and Ozone columns are never recomputed redundantly across direct & sky paths
// (Bruneton & Neyret 2008).
float3 evaluateUnifiedOrbitalSkyHemisphereRadiance(
    float apparentSunElevationSine,
    float apparentSunElevationDegrees,
    float solarAirMass,
    float3 rayleighOpticalDepth,
    float3 ozoneOpticalDepth,
    float aerosolOpticalDepth,
    float atmosphericPresence,
    float solarIrradianceScale
) {
    const float solarDrivenAtmosphericPresence = atmosphericPresence * saturate(solarIrradianceScale);
    const float twilightAttenuation = (apparentSunElevationDegrees >= 0.0) ? 1.0 : exp(apparentSunElevationDegrees * 0.34);
    if (twilightAttenuation < 1.0e-5 || solarIrradianceScale <= 1.0e-7) {
        return kNightAirglowRadiance * (kPi * kSkyHemisphereIrradianceWeight * solarDrivenAtmosphericPresence);
    }

    const float lowSunFactor = exp(-max(0.0, apparentSunElevationDegrees) / 9.0);
    const float twilightHorizonWindow =
        (1.0 - smoothstep(-0.6, 4.2, apparentSunElevationDegrees)) *
        smoothstep(-6.5, -1.8, apparentSunElevationDegrees);
    const float aerosolReddening = min(1.6, 0.35 + aerosolOpticalDepth * 4.5);
    const float radianceScale = kSkyDomeRadianceExposureScale * 0.44 * twilightAttenuation * solarIrradianceScale;

    const float ozoneTwilightWindow =
        (1.0 - smoothstep(-0.5, 5.0, apparentSunElevationDegrees)) *
        smoothstep(-16.0, -7.0, apparentSunElevationDegrees);
    float ozoneTwilightBase = 0.0;
    if (ozoneTwilightWindow > 0.0) {
        const float ozoneOffset = (apparentSunElevationDegrees + 3.8) / 4.2;
        ozoneTwilightBase =
            exp(-ozoneOffset * ozoneOffset) * ozoneTwilightWindow * exp(-aerosolOpticalDepth * 0.5) *
            atmosphericPresence * solarIrradianceScale;
    }

    static const float3 kTwilightAngstromRatios = float3(0.78, 1.05, 1.48);
    static const float3 kOzoneTwilightTint = float3(0.006, 0.012, 0.026);
    static const float3 kTwilightHorizonArchTint = float3(0.24, 0.032, 0.055);

    const float3 mieOpticalDepth =
        aerosolOpticalDepth *
        kAerosolSpectralScaling *
        (float3(1.0, 1.0, 1.0) + twilightHorizonWindow * (kTwilightAngstromRatios - float3(1.0, 1.0, 1.0)));
    const float3 solarTransmittance = exp(
        -(rayleighOpticalDepth +
          mieOpticalDepth * 0.95 +
          ozoneOpticalDepth * (1.0 + lowSunFactor * 2.1 + twilightHorizonWindow * 1.4)) *
        solarAirMass
    );
    const float3 multiScatterSolarFactor =
        0.28 * exp(-ozoneOpticalDepth * (solarAirMass * 0.8)) *
        max(float3(0.08, 0.08, 0.08), solarTransmittance);
    const float3 mieAlbedoLowSun = kAerosolSingleScatteringAlbedo * (1.0 + lowSunFactor * 0.65);
    const float asymmetrySquared = kAerosolPhaseAsymmetry * kAerosolPhaseAsymmetry;
    const float3 multiScatterOpticalDepth =
        rayleighOpticalDepth * 0.65 + mieOpticalDepth * 0.45;
    const float3 scaledNightAirglowRadiance = kNightAirglowRadiance * solarDrivenAtmosphericPresence;

    // Zenith path: viewElevationSine = 1.0, Kasten-Young air mass = 0.999712, cosTheta = max(0, sunY).
    static const float kZenithViewAirMass = 0.99971199;
    const float zenithScatteringCosine = max(0.0, apparentSunElevationSine);
    const float zenithRayleighPhase = 0.75 * (1.0 + zenithScatteringCosine * zenithScatteringCosine);
    const float zenithMieDenominator =
        max(0.04, 1.0 + asymmetrySquared - 2.0 * kAerosolPhaseAsymmetry * zenithScatteringCosine);
    const float zenithMiePhase =
        ((1.0 - asymmetrySquared) / (zenithMieDenominator * sqrt(zenithMieDenominator))) * 0.22;
    const float zenithHorizonArchWeight =
        (twilightHorizonWindow > 0.0 && zenithScatteringCosine > 0.0)
            ? (twilightHorizonWindow * aerosolReddening * pow(zenithScatteringCosine, 2.2) * 0.00822975 *
               atmosphericPresence * solarIrradianceScale)
            : 0.0;
    const float3 zenithRadiance =
        (solarTransmittance *
             ((float3(1.0, 1.0, 1.0) - exp(-rayleighOpticalDepth * kZenithViewAirMass)) * zenithRayleighPhase +
              (float3(1.0, 1.0, 1.0) - exp(-mieOpticalDepth * kZenithViewAirMass)) * zenithMiePhase * mieAlbedoLowSun) +
         (float3(1.0, 1.0, 1.0) - exp(-multiScatterOpticalDepth * kZenithViewAirMass)) * multiScatterSolarFactor) *
            radianceScale +
        ozoneTwilightBase * kOzoneTwilightTint +
        zenithHorizonArchWeight * kTwilightHorizonArchTint +
        scaledNightAirglowRadiance;

    // Representative horizon path: viewElevationSine = 0.095, Kasten-Young air mass = 9.592105, cosTheta = 0.0.
    static const float kHorizonViewAirMass = 9.59210534;
    static const float kHorizonRayleighPhase = 0.75;
    static const float kHorizonMiePhase = 0.05660372; // ((1 - g^2) / (1 + g^2)^1.5) * 0.22 for g = 0.72
    const float3 horizonRadiance =
        (solarTransmittance *
             ((float3(1.0, 1.0, 1.0) - exp(-rayleighOpticalDepth * kHorizonViewAirMass)) * kHorizonRayleighPhase +
              (float3(1.0, 1.0, 1.0) - exp(-mieOpticalDepth * kHorizonViewAirMass)) * kHorizonMiePhase * mieAlbedoLowSun) +
         (float3(1.0, 1.0, 1.0) - exp(-multiScatterOpticalDepth * kHorizonViewAirMass)) * multiScatterSolarFactor) *
            radianceScale +
        (ozoneTwilightBase * (0.38 + 0.62 * 0.095)) * kOzoneTwilightTint +
        scaledNightAirglowRadiance;

    return (zenithRadiance * 0.55 + horizonRadiance * 0.45) * (kPi * kSkyHemisphereIrradianceWeight);
}

// Unified spherical-planet solar irradiance for OrbitalGlobe & high-altitude space flight sharing the
// exact pressure-gated Kasten-Young (1989) air mass, Bennett (1982) refraction, Rayleigh/Mie/Ozone
// optical depths (Bruneton & Neyret 2008), and AgX exposure adaptation as EvaluateSkyLight.cpp.
float3 evaluateOrbitalGlobeLight(
    float3 radialNormal,
    float3 slopedNormal,
    float3 sunDirection,
    float openOcclusion,
    bool unlitMode,
    float atmosphericOpticalDepthScale,
    float solarIrradianceScale,
    out float exposureOut
) {
    if (unlitMode) {
        // Explicit cartographic NW topographic hillshade diagnostic visualization mode (not physical sunlight).
        const float3 poleY = float3(0.0, 1.0, 0.0);
        const float3 eastCandidate = cross(poleY, radialNormal);
        const float eastLength = length(eastCandidate);
        const float3 localEast = (eastLength > 1.0e-4) ? (eastCandidate / eastLength) : float3(1.0, 0.0, 0.0);
        const float3 localNorth = normalize(cross(radialNormal, localEast));
        const float3 northwestKeyLight = normalize(radialNormal * 0.72 + localNorth * 0.48 - localEast * 0.48);
        const float reliefHillshade = max(dot(slopedNormal, northwestKeyLight), 0.0);
        exposureOut = kAgxMiddayExposure;
        return float3(1.0, 1.0, 1.0) * (1.50 + 1.85 * reliefHillshade);
    }

    const float clampedSolarScale = max(solarIrradianceScale, 0.0);
    const float trueSunElevationSine = clamp(dot(radialNormal, sunDirection), -1.0, 1.0);
    // Solar angular radius at 1 AU = 0.00465047 rad (~0.2665 deg), matching EvaluateSkyLight.cpp and SkyDome.frag.slang.
    static const float kSolarAngularRadiusSine = 0.00465047;

    // Fast vacuum path: zero refraction, unit Beer-Lambert transmittance, zero atmospheric scattering or night fill
    // — skips all asin/sin/tan/exp/pow atmospheric transcendental calls on airless worlds.
    if (atmosphericOpticalDepthScale <= 1.0e-6) {
        const float solarDiscVisibility =
            smoothstep(-kSolarAngularRadiusSine, kSolarAngularRadiusSine, trueSunElevationSine);
        const float daytimeAdaptationFactor = smoothstep(-0.08, 0.20, trueSunElevationSine);
        exposureOut = lerp(kAgxNightExposure, kAgxMiddayExposure, daytimeAdaptationFactor);
        const float slopeSunCosine = max(dot(slopedNormal, sunDirection), 0.0);
        return float3(1.0, 1.0, 1.0) *
               (kDirectSolarIrradianceExposureScale * clampedSolarScale * solarDiscVisibility * slopeSunCosine);
    }

    const float atmosphericPresence = saturate(atmosphericOpticalDepthScale);
    const float apparentSunElevationRadians =
        applyBennettHorizonRefractionRadians(asin(trueSunElevationSine), atmosphericOpticalDepthScale);
    const float apparentSunElevationSine = sin(apparentSunElevationRadians);
    const float slopeSunCosine = max(dot(slopedNormal, sunDirection), 0.0);

    const float horizonFadeLowerSine = lerp(-kSolarAngularRadiusSine, -0.016, atmosphericPresence);
    const float horizonFadeUpperSine = lerp(kSolarAngularRadiusSine, 0.008, atmosphericPresence);
    const float solarDiscVisibility = smoothstep(horizonFadeLowerSine, horizonFadeUpperSine, apparentSunElevationSine);

    const float daytimeAdaptationFactor = smoothstep(-0.08, 0.20, apparentSunElevationSine);
    exposureOut = lerp(kAgxNightExposure, kAgxMiddayExposure, daytimeAdaptationFactor);

    const float apparentSunElevationDegrees = apparentSunElevationRadians * (180.0 * kInvPi);
    const float solarAirMass = evaluateKastenYoungOpticalAirMass(max(-0.012, apparentSunElevationRadians));
    const float3 rayleighOpticalDepth = kRayleighZenithOpticalDepth * atmosphericOpticalDepthScale;
    const float3 ozoneOpticalDepth = kOzoneChappuisOpticalDepth * atmosphericOpticalDepthScale;
    const float aerosolOpticalDepth = kBaselineAerosolOpticalDepth * atmosphericOpticalDepthScale;

    float3 directSolarRadiance = float3(0.0, 0.0, 0.0);
    if (solarDiscVisibility > 0.0 && clampedSolarScale > 0.0) {
        const float horizonReddeningFactor = 1.0 - smoothstep(-0.5, 3.5, apparentSunElevationDegrees);
        const float ozoneTangentMultiplier = 1.0 + horizonReddeningFactor * 1.45;
        static const float3 kHorizonAerosolSpectralShift = float3(-0.18, 0.12, 0.45);
        const float3 totalZenithOpticalDepth =
            rayleighOpticalDepth +
            aerosolOpticalDepth *
                kAerosolSpectralScaling *
                (float3(1.0, 1.0, 1.0) + kHorizonAerosolSpectralShift * horizonReddeningFactor) +
            ozoneOpticalDepth * ozoneTangentMultiplier;
        directSolarRadiance =
            exp(-totalZenithOpticalDepth * solarAirMass) *
            (kDirectSolarIrradianceExposureScale * clampedSolarScale * solarDiscVisibility);
    }

    const float3 rawHemisphereIrradiance = evaluateUnifiedOrbitalSkyHemisphereRadiance(
        apparentSunElevationSine,
        apparentSunElevationDegrees,
        solarAirMass,
        rayleighOpticalDepth,
        ozoneOpticalDepth,
        aerosolOpticalDepth,
        atmosphericPresence,
        clampedSolarScale
    );
    const float rawHemisphereLuminance = dot(rawHemisphereIrradiance, float3(0.2126, 0.7152, 0.0722));
    // Atmospheric night airglow requires both atmospheric presence and a non-zero solar energy source (#126 P2).
    const float nightFloorFadeWeight =
        exp(-rawHemisphereLuminance / 0.08) * (atmosphericPresence * saturate(clampedSolarScale));
    const float3 skyAmbientIrradiance =
        rawHemisphereIrradiance + kNightScotopicVisibilityFloor * nightFloorFadeWeight;

    return skyAmbientIrradiance * openOcclusion + directSolarRadiance * slopeSunCosine;
}

// --- Physical Planck (1901) + Wyman, Sloan & Shirley (2013) CIE 1931 -> linear sRGB blackbody ---
// Reference temperature [K] and Rec. 709 linear sRGB luminance of the unscaled 16-bin 380-780 nm
// quadrature at 1800 K (matching BlackbodyRadiation.cpp to < 0.04% across 650..3200 K).
static const float kBlackbodyReferenceTemperatureKelvin = 1800.0;
static const float kBlackbodyReferenceLinearLuminanceAt1800K = 5.8013436e-5;
// Visual exposure choice [linear radiance units]: CIE Rec. 709 luminance at 1800 K calibrated for
// AgX 16.5 EV magma headroom (yields linear sRGB {1.462, 0.320, 0.000} at 1800 K).
static const float kBlackbodyExposureLuminanceAtReference = 0.54;
// Smooth C1 visibility taper [K] strictly below the ~798 K physical Draper point (Draper 1847):
// at 650 K physical radiance is 1.07e-10 of 1800 K (< 10^-7 of an 8-bit sRGB step), eliminating
// any discontinuity around 700 K while short-circuiting cold terrain pixels below 550 K.
static const float kBlackbodyVisibilityStartKelvin = 550.0;
static const float kBlackbodyVisibilityFullKelvin = 650.0;

// Exact pre-evaluated 16-bin 25 nm midpoint quadrature over 380-780 nm of Wyman, Sloan & Shirley (2013)
// CIE 1931 2-degree standard observer matching functions folded with Planck's wavelength^-5 factor and
// CODATA 2018 c_2 = 1.43877688e7 nm*K:
//   row = float4(c_2 / wavelengthNanometers, cieX / wavelengthUm^5, cieY / wavelengthUm^5, cieZ / wavelengthUm^5).
// Eliminates 112 per-fragment Gaussian exp() calls compared to runtime evaluation with identical accuracy.
static const float4 kBlackbodyCie1931SpectralWeights[16] = {
    float4(36656.7357,  0.3294709,  0.0763930,   2.8689831), // 392.5 nm
    float4(34461.7216,  8.8691979,  0.3596069,  39.6657970), // 417.5 nm
    float4(32514.7317, 21.2828236,  1.2979502, 103.7061776), // 442.5 nm
    float4(30775.9760,  9.6426892,  3.5916375,  63.2640952), // 467.5 nm
    float4(29213.7437,  0.7060517,  8.1825908,  14.0049797), // 492.5 nm
    float4(27802.4517,  1.4272762, 17.6757217,   2.6828207), // 517.5 nm
    float4(26521.2328,  6.7680012, 20.6112307,   0.3510853), // 542.5 nm
    float4(25352.8965, 12.4279528, 16.3689830,   0.0286710), // 567.5 nm
    float4(24283.1541, 14.1937033, 10.0207935,   0.0014585), // 592.5 nm
    float4(23300.0304,  9.9885495,  4.5009259,   0.0000462), // 617.5 nm
    float4(22393.4144,  3.7259443,  1.4342810,   0.0000009), // 642.5 nm
    float4(21554.7098,  0.7295826,  0.3174679,   0.0000000), // 667.5 nm
    float4(20776.5614,  0.0749508,  0.0484292,   0.0000000), // 692.5 nm
    float4(20052.6394,  0.0040376,  0.0050803,   0.0000000), // 717.5 nm
    float4(19377.4664,  0.0001140,  0.0003662,   0.0000000), // 742.5 nm
    float4(18746.2785,  0.0000017,  0.0000181,   0.0000000), // 767.5 nm
};

// Integrates Planck spectral radiance B_lambda(lambda, T) against Wyman-Sloan-Shirley (2013) CIE 1931
// matching functions over 380-780 nm (16-bin 25 nm midpoint quadrature) and converts CIE XYZ (D65) to
// linear sRGB (IEC 61966-2-1), normalized to kBlackbodyExposureLuminanceAtReference at 1800 K.
float3 computePhysicalBlackbodyLinearColor(float temperatureKelvin) {
    if (temperatureKelvin <= kBlackbodyVisibilityStartKelvin) {
        return float3(0.0, 0.0, 0.0);
    }
    const float visibilityTaper = smoothstep(
        kBlackbodyVisibilityStartKelvin, kBlackbodyVisibilityFullKelvin, temperatureKelvin
    );
    const float inverseTemperatureKelvin = 1.0 / temperatureKelvin;

    float3 tristimulusXyz = float3(0.0, 0.0, 0.0);
    [unroll]
    for (int sampleIndex = 0; sampleIndex < 16; ++sampleIndex) {
        const float4 spectralRow = kBlackbodyCie1931SpectralWeights[sampleIndex];
        const float exponent = spectralRow.x * inverseTemperatureKelvin;
        if (exponent < 80.0) {
            tristimulusXyz += spectralRow.yzw / (exp(exponent) - 1.0);
        }
    }

    // Standard IEC 61966-2-1 CIE XYZ (D65) to linear sRGB matrix (matching BlackbodyRadiation.cpp).
    const float3 unscaledLinearRgb = max(
        float3(
            3.2406 * tristimulusXyz.x - 1.5372 * tristimulusXyz.y - 0.4986 * tristimulusXyz.z,
            -0.9689 * tristimulusXyz.x + 1.8758 * tristimulusXyz.y + 0.0415 * tristimulusXyz.z,
            0.0557 * tristimulusXyz.x - 0.2040 * tristimulusXyz.y + 1.0570 * tristimulusXyz.z
        ),
        float3(0.0, 0.0, 0.0)
    );
    const float exposureScale =
        (kBlackbodyExposureLuminanceAtReference / kBlackbodyReferenceLinearLuminanceAt1800K) * visibilityTaper;
    return unscaledLinearRgb * exposureScale;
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
float4 fsMain(VertexOutput input, bool isFrontFace : SV_IsFrontFace) : SV_Target {
    const bool isOrbitalGlobeView = (worldFragmentUniforms.viewFlags.x > 0.5);
    const bool isSurfaceHorizonPass = (worldFragmentUniforms.viewFlags.y > 0.5);
    const bool isOrbitalUnlit = isOrbitalGlobeView && (worldFragmentUniforms.orbitalAnchorAndUnlit.w > 0.5);
    const bool isOrbitalFlatMap = isOrbitalGlobeView && (worldFragmentUniforms.orbitalFlatParams.x > 0.5);
    const uint orbitalDiagnosticOverlayMode =
        isOrbitalGlobeView ? uint(worldFragmentUniforms.orbitalDiagnosticParameters.x + 0.5) : 0u;
    const float atmosphericWeight = saturate(worldFragmentUniforms.viewFlags.w);
    const bool isSurfaceUnderside = (!isOrbitalGlobeView && !isFrontFace);
    const float cameraSubmergenceDepthMeters =
        isOrbitalGlobeView ? 0.0 : max(worldFragmentUniforms.skyAmbientRadiance.w, 0.0);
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

    const float3 rawGeometricNormal = normalize(input.normalDirection);
    const float3 geometricNormal = isSurfaceUnderside ? -rawGeometricNormal : rawGeometricNormal;

    float3 linearColor = float3(0.0, 0.0, 0.0);
    if (orbitalDiagnosticOverlayMode > 0u) {
        // Fast uniform GPU-only perceptually uniform scientific overlay path with subtle cartographic relief
        // hillshading (van der Walt & Smith 2015; Crameri et al. 2020), bypassing unused surface micro-normals,
        // 4-cascade shadows, Planck spectral integration, Fresnel, and AgX tone mapping (#97 Pass 2).
        const float3 radialNormal = normalize(input.surfaceLocalPosition);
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
            input.vertexMaterialColorAndEmissivity.x
        );
        linearColor = saturate(scientificLinearRgb * reliefModulation);
    } else {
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

    // Physical Planck + CIE 1931 blackbody thermal emission (visible on both day & night sides).
    const float3 rawBlackbody =
        computePhysicalBlackbodyLinearColor(surfaceTemperatureKelvin) * materialEmissivity;
    // Smooth C1 blend into surface-only molten crust visual contrast (never applied in orbital views).
    const float magmaSkinBlendWeight = isOrbitalGlobeView ? 0.0 : smoothstep(1.0e-5, 2.0e-3, rawBlackbody.x);

    // Perturb shading normal slightly with Nyquist-filtered rock micro-relief on cool solid terrain.
    const float bumpWeight = lerp(0.22 * atmosphericWeight, 0.02, magmaSkinBlendWeight);
    const float3 shadingNormal = normalize(
        geometricNormal + float3(-microSlopeXZ.x, 0.0, -microSlopeXZ.y) * bumpWeight
    );

    const float openOcclusion = saturate(input.ambientOcclusionFactor);
    const float3 cameraOffset = worldFragmentUniforms.cameraPositionMeters.xyz - input.surfaceLocalPosition;
    const float viewRangeMeters = length(cameraOffset);
    const float3 viewDir = cameraOffset / max(viewRangeMeters, 1.0e-4);

    const float surfaceAtmosphericOpticalDepthScale = max(worldFragmentUniforms.sunDirectRadiance.w, 0.0);
    const float solarIrradianceScale = max(worldFragmentUniforms.groundBounceRadiance.w, 0.0);
    float exposure = worldFragmentUniforms.cameraPositionMeters.w;
    float3 reflectedRadiance = float3(0.0, 0.0, 0.0);

    if (isOrbitalGlobeView || atmosphericWeight < 0.001) {
        float orbitalExposure = kAgxMiddayExposure;
        const float3 radialNormal = isOrbitalGlobeView ? normalize(input.surfaceLocalPosition) : geometricNormal;
        const float3 orbitalLight = evaluateOrbitalGlobeLight(
            radialNormal,
            geometricNormal,
            sunDirection,
            openOcclusion,
            isOrbitalUnlit,
            surfaceAtmosphericOpticalDepthScale,
            solarIrradianceScale,
            orbitalExposure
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
        const float roughness = lerp(0.78, 0.35, magmaSkinBlendWeight);
        const float shininess = lerp(42.0, 8.0, roughness);
        const float specNorm = (shininess + 2.0) * 0.125;
        const float3 specular =
            worldFragmentUniforms.sunDirectRadiance.xyz *
            (fresnel * pow(ndh, shininess) * specNorm * 0.16 * directSunDot * shadowLit);

        const float3 surfaceRadiance = texturedAlbedo * surfaceLight * kInvPi + specular;
        if (atmosphericWeight < 0.999) {
            float orbitalExposure = kAgxMiddayExposure;
            const float3 orbitalLight = evaluateOrbitalGlobeLight(
                geometricNormal,
                geometricNormal,
                sunDirection,
                openOcclusion,
                false,
                surfaceAtmosphericOpticalDepthScale,
                solarIrradianceScale,
                orbitalExposure
            );
            const float3 orbitalRadiance = texturedAlbedo * orbitalLight * kInvPi;
            reflectedRadiance = lerp(orbitalRadiance, surfaceRadiance, atmosphericWeight);
            exposure = lerp(orbitalExposure, exposure, atmosphericWeight);
        } else {
            reflectedRadiance = surfaceRadiance;
        }
    }

    float3 thermalEmissionRadiance = rawBlackbody;
    if (magmaSkinBlendWeight > 0.0) {
        const float3 chromaticity = rawBlackbody / max(rawBlackbody.x, 1.0e-5);
        // Visual look-development log-compressed molten crust modulation for close-up surface magma
        // under AgX 16.5 EV headroom: preserves dark cooled skin vs incandescent cracks.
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
        const float3 modulatedMagmaRadiance = magmaHue * exposedIntensity * moltenColorShift;
        thermalEmissionRadiance = lerp(rawBlackbody, modulatedMagmaRadiance, magmaSkinBlendWeight);
    }

    float3 hdrRadiance = (reflectedRadiance + thermalEmissionRadiance) * edgeFactor;

    // Physical submerged optics when viewing the underside of a liquid surface or diving beneath waves (#127):
    // - Underside faces render either a Snell-window ceiling (n_water ~= 1.333, critical cosine ~= 0.661)
    //   for translucent liquids or optically dense thermal radiance for molten magma.
    // - Beer-Lambert bulk spectral extinction (Pope & Fry 1997 for pure water; high opacity for molten rock)
    //   attenuates distant geometry smoothly into bulk fluid radiance.
    if (isSurfaceUnderside) {
        if (rawBlackbody.x > 1.0e-5) {
            hdrRadiance = max(hdrRadiance * 0.65, thermalEmissionRadiance * 0.85);
        } else {
            const float undersideViewCosine = saturate(dot(geometricNormal, viewDir));
            const float snellWindowFactor = smoothstep(0.58, 0.74, undersideViewCosine);
            const float3 refractedSkyRadiance =
                (worldFragmentUniforms.skyAmbientRadiance.xyz * 0.85 +
                 worldFragmentUniforms.sunDirectRadiance.xyz * 0.25) *
                exp(-cameraSubmergenceDepthMeters * float3(0.42, 0.14, 0.08));
            const float3 internalReflectionRadiance =
                texturedAlbedo * (worldFragmentUniforms.skyAmbientRadiance.xyz * 0.22 + float3(0.008, 0.022, 0.032));
            hdrRadiance = lerp(internalReflectionRadiance, refractedSkyRadiance, snellWindowFactor);
        }
    }

    if (cameraSubmergenceDepthMeters > 0.0) {
        const uint submergedMaterialIndex = min(uint(worldFragmentUniforms.skySideRadiance.w + 0.5), 127u);
        const GpuMaterialParameters submergedMaterial = materialTable[submergedMaterialIndex];
        const float submergedTemperatureKelvin = max(worldFragmentUniforms.skyAntiRadiance.w, 1.0);
        const float3 submergedBlackbody =
            computePhysicalBlackbodyLinearColor(submergedTemperatureKelvin) *
            submergedMaterial.opticalSurfaceAndEmission.w;
        const bool isIncandescentFluid = (submergedBlackbody.x > 1.0e-5);
        // Pure water spectral absorption (Pope & Fry 1997) vs optically dense silicate magma.
        const float3 spectralExtinctionPerMeter = isIncandescentFluid
            ? float3(2.8, 3.6, 4.8)
            : float3(0.42, 0.14, 0.08);
        const float opticalPathMeters = viewRangeMeters + 0.35 * cameraSubmergenceDepthMeters;
        const float3 fluidTransmittance = exp(-spectralExtinctionPerMeter * opticalPathMeters);
        const float3 depthLightAttenuation = exp(-cameraSubmergenceDepthMeters * float3(0.24, 0.09, 0.05));
        const float3 bulkFluidRadiance = isIncandescentFluid
            ? (submergedBlackbody * 0.72)
            : (submergedMaterial.opticalSurfaceAndEmission.xyz *
                   (worldFragmentUniforms.skyAmbientRadiance.xyz * 0.45 +
                    worldFragmentUniforms.sunDirectRadiance.xyz * 0.18) *
                   depthLightAttenuation +
               float3(0.004, 0.014, 0.022) * depthLightAttenuation);
        hdrRadiance = hdrRadiance * fluidTransmittance + bulkFluidRadiance * (float3(1.0, 1.0, 1.0) - fluidTransmittance);
    }

    linearColor = agxToneMap(hdrRadiance, exposure);
    }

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
