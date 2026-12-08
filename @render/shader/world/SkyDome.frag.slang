// Physical Sun disc with Eddington (1926) / Hestroffer & Magnan (1998) / Cox (2000) broadband limb darkening
// at true 1 AU angular diameter (~0.533 deg), atmospheric optical-depth-gated Rayleigh (1871) & Mie
// (Henyey & Greenstein 1941; Nishita et al. 1993; Bruneton & Neyret 2008) sky dome and spherical limb,
// deterministic sidereal starfield locked to the inertial frame, submerged Snell-window / bulk fluid
// near-plane coverage (Pope & Fry 1997), and Troy Sobotka (2023) 16.5 EV AgX tone mapping (266 lines).
#include "simulation/PhaseEquilibriumCommon.slang"
#include "world/CameraDisplayTransform.slang"
#include "world/PhysicalBlackbodyCommon.slang"
#include "SiderealStarfield.slang"
#include "SkyAtmosphericShell.slang"

struct SkyDomeUniforms {
    float4x4 cameraRelativeInverseViewProjection;
    float4 sunDirectionAndSolarScale;
    float4 celestialBasisEastOrAxisX;
    float4 celestialBasisUpOrAxisY;
    float4 celestialBasisSouthOrAxisZ;
    float4 atmosphereAndExposure;
    float4 skyAmbientIrradiance;
    float4 sunDirectIrradiance;
    float4 atmosphereObserverPositionAndRadius;
    float4 atmosphericSunDirectionAndPressureScale;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SkyDomeUniforms> skyDomeUniforms : register(b0, space3);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space2);
StructuredBuffer<float4> cameraSubmergenceState : register(t1, space2);
#else
ConstantBuffer<SkyDomeUniforms> skyDomeUniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<float4> cameraSubmergenceState;
#endif

static const float kDegreesPerRadian = 57.2957795130823208768;
static const float kRadiansPerDegree = 0.01745329251994329577;
// IAU 2015 nominal solar radius R_sun = 6.957e8 m at 1 AU = 1.495978707e11 m -> angular radius 0.26645 deg (diameter 0.5329 deg).
static const float kSolarAngularRadiusRadians = 0.00465047;

struct SkyDomeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 unnormalizedViewRay : TEXCOORD0;
};

// Dimensionless Kasten & Young (1989) relative optical air mass for spherical atmospheric shells.
float evaluateKastenYoungAirMass(float elevationRadians) {
    const float clampedDegrees = max(-1.0, elevationRadians * kDegreesPerRadian);
    const float denominator =
        sin(max(0.0, clampedDegrees) * kRadiansPerDegree) +
        0.50572 * pow(clampedDegrees + 6.07995, -1.6364);
    return min(38.0, 1.0 / max(denominator, 1.0e-3));
}

// Optical-depth-gated Rayleigh + Mie + Chappuis ozone sky scattering (Rayleigh 1871; Henyey & Greenstein 1941;
// Nishita et al. 1993; Bruneton & Neyret 2008). Returns exact zero radiance and unit transmittance in vacuum.
float3 evaluateAtmosphericSkyRadiance(
    float3 viewDirectionUnit,
    float3 sunDirectionUnit,
    float atmosphericColumnScale,
    float solarLuminosityScale,
    out float3 solarTransmittanceOut,
    out float3 starlightTransmittanceOut
) {
    solarTransmittanceOut = float3(1.0, 1.0, 1.0);
    starlightTransmittanceOut = float3(1.0, 1.0, 1.0);
    if (atmosphericColumnScale <= 1.0e-5) {
        return float3(0.0, 0.0, 0.0);
    }

    const float sunElevationSine = clamp(sunDirectionUnit.y, -1.0, 1.0);
    const float sunElevationRadians = asin(sunElevationSine);
    const float sunElevationDegrees = sunElevationRadians * kDegreesPerRadian;
    const float twilightWeight = (sunElevationDegrees >= 0.0) ? 1.0 : exp(sunElevationDegrees * 0.34);

    const float sunAirMass = evaluateKastenYoungAirMass(max(-0.012, sunElevationRadians));
    const float viewElevationSine = max(viewDirectionUnit.y, 0.015);
    const float viewAirMass = evaluateKastenYoungAirMass(asin(viewElevationSine));
    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);

    // 1-bar reference vertical optical depths scaled strictly by authoritative atmospheric column density.
    const float3 rayleighOpticalDepth = referenceRayleighOpticalDepth * atmosphericColumnScale;
    const float3 mieOpticalDepth = referenceMieOpticalDepth * atmosphericColumnScale;
    const float3 ozoneOpticalDepth = referenceOzoneOpticalDepth * atmosphericColumnScale;

    const float lowSunFactor = exp(-max(0.0, sunElevationDegrees) / 9.0);
    const float3 solarColumnOpticalDepth =
        rayleighOpticalDepth +
        mieOpticalDepth * 0.95 +
        ozoneOpticalDepth * (1.0 + lowSunFactor * 2.1);
    solarTransmittanceOut = exp(-solarColumnOpticalDepth * sunAirMass);
    starlightTransmittanceOut = exp(-(rayleighOpticalDepth + mieOpticalDepth + ozoneOpticalDepth) * viewAirMass);

    if (twilightWeight <= 1.0e-5 || solarLuminosityScale <= 1.0e-5) {
        return float3(0.0, 0.0, 0.0);
    }

    const float rayleighPhase = 0.75 * (1.0 + cosineScatteringAngle * cosineScatteringAngle);
    const float mieAsymmetry = referenceMieAsymmetry;
    const float mieAsymmetrySquared = mieAsymmetry * mieAsymmetry;
    const float mieDenominator = max(0.035, 1.0 + mieAsymmetrySquared - 2.0 * mieAsymmetry * cosineScatteringAngle);
    const float miePhase = 0.22 * (1.0 - mieAsymmetrySquared) / pow(mieDenominator, 1.5);

    const float3 rayleighSingleScatter = (1.0 - exp(-rayleighOpticalDepth * viewAirMass)) * rayleighPhase;
    const float3 mieSingleScatter =
        (1.0 - exp(-mieOpticalDepth * viewAirMass)) * miePhase * float3(0.92, 0.90, 0.87) * (1.0 + lowSunFactor * 0.65);
    const float3 multipleScatter =
        (1.0 - exp(-(rayleighOpticalDepth * 0.65 + mieOpticalDepth * 0.45) * viewAirMass)) *
        0.28 * exp(-ozoneOpticalDepth * sunAirMass * 0.8);

    const float horizonVisibilityMask = smoothstep(-0.08, 0.01, viewDirectionUnit.y);
    const float skyRadianceScale = 1.25 * twilightWeight * solarLuminosityScale * horizonVisibilityMask;
    return (
        solarTransmittanceOut * (rayleighSingleScatter + mieSingleScatter) +
        multipleScatter * max(float3(0.08, 0.08, 0.08), solarTransmittanceOut)
    ) * skyRadianceScale;
}

[shader("fragment")]
float4 fsMain(SkyDomeVertexOutput input) : SV_Target {
    const float3 viewDirectionUnit = normalize(input.unnormalizedViewRay);
    const float3 sunDirectionUnit = normalize(skyDomeUniforms.sunDirectionAndSolarScale.xyz);
    const float solarLuminosityScale = max(skyDomeUniforms.sunDirectionAndSolarScale.w, 0.0);
    const float toneMapExposure = max(skyDomeUniforms.atmosphereAndExposure.y, 0.01);
    const bool isOrbitalGlobeView = (skyDomeUniforms.atmosphereAndExposure.z > 0.5);
    const bool enableSunDisc = (skyDomeUniforms.atmosphereAndExposure.w > 0.5);
    const float4 authoritativeSubmergence = cameraSubmergenceState[0];
    const float cameraSubmergenceDepthMeters =
        isOrbitalGlobeView ? 0.0 : max(authoritativeSubmergence.x, 0.0);
    bool isIncandescentSubmergedFluid = false;
    float3 submergedBulkRadiance = float3(0.0, 0.0, 0.0);
    if (cameraSubmergenceDepthMeters > 0.0) {
        const uint submergedMaterialIndex = min(uint(authoritativeSubmergence.y + 0.5), 127u);
        const GpuMaterialParameters submergedMaterial = materialTable[submergedMaterialIndex];
        const float submergedTemperatureKelvin = max(authoritativeSubmergence.z, 1.0);
        const float3 submergedBlackbody =
            computePhysicalBlackbodyLinearColor(submergedTemperatureKelvin) *
            submergedMaterial.opticalSurfaceAndEmission.w;
        isIncandescentSubmergedFluid = (submergedBlackbody.x > 1.0e-5);
        const float3 depthLightAttenuation = exp(-cameraSubmergenceDepthMeters * float3(0.24, 0.09, 0.05));
        submergedBulkRadiance = isIncandescentSubmergedFluid
            ? (submergedBlackbody * 0.72)
            : (submergedMaterial.opticalSurfaceAndEmission.xyz *
                   (skyDomeUniforms.skyAmbientIrradiance.xyz * 0.45 +
                    skyDomeUniforms.sunDirectIrradiance.xyz * 0.18) *
                   depthLightAttenuation +
               float3(0.004, 0.014, 0.022) * depthLightAttenuation);
    }

    // Optically dense incandescent fluid (e.g. molten magma): even when the free surface lies inside
    // the 8 cm camera near plane (0 < depth < 0.08 m), never reveal stars or empty sky (#127 P2).
    if (cameraSubmergenceDepthMeters > 0.0 && isIncandescentSubmergedFluid) {
        const float3 toneMappedMagma = applyAgxToneMapping(submergedBulkRadiance, toneMapExposure);
        return float4(encodeLinearToSrgb(toneMappedMagma), 1.0);
    }

    const float3 viewRayRightPerPixel = ddx(input.unnormalizedViewRay);
    const float3 viewRayDownPerPixel = ddy(input.unnormalizedViewRay);

    float3 solarTransmittance = float3(1.0, 1.0, 1.0);
    float3 starlightTransmittance = float3(1.0, 1.0, 1.0);
    float3 skyDomeRadiance = float3(0.0, 0.0, 0.0);
    const float surfacePressureScale = skyDomeUniforms.atmosphericSunDirectionAndPressureScale.w;
    if (surfacePressureScale > 0.0) {
        const float3 observerPositionMeters = skyDomeUniforms.atmosphereObserverPositionAndRadius.xyz;
        const float planetRadiusMeters = skyDomeUniforms.atmosphereObserverPositionAndRadius.w;
        const float densityScaleHeightMeters = skyDomeUniforms.atmosphereAndExposure.x;
        const float observerAltitudeInScaleHeights =
            max(0.0, length(observerPositionMeters) - planetRadiusMeters) / densityScaleHeightMeters;
        // Blend the near-ground lighting approximation into the curved ray integral across 2–4 scale heights.
        const float shellWeight = isOrbitalGlobeView ? 1.0 : smoothstep(2.0, 4.0, observerAltitudeInScaleHeights);
        if (shellWeight < 1.0) {
            skyDomeRadiance = evaluateAtmosphericSkyRadiance(
                viewDirectionUnit, sunDirectionUnit,
                surfacePressureScale * exp(-observerAltitudeInScaleHeights), solarLuminosityScale,
                solarTransmittance, starlightTransmittance
            );
        }
        if (shellWeight > 0.0) {
            float3 shellTransmittance;
            const float3 shellRadiance = evaluateAtmosphericShellRadiance(
                viewDirectionUnit, skyDomeUniforms.atmosphericSunDirectionAndPressureScale.xyz,
                solarLuminosityScale, observerPositionMeters, planetRadiusMeters,
                densityScaleHeightMeters, surfacePressureScale, kSolarAngularRadiusRadians, shellTransmittance
            );
            skyDomeRadiance = lerp(skyDomeRadiance, shellRadiance, shellWeight);
            solarTransmittance = lerp(solarTransmittance, shellTransmittance, shellWeight);
            starlightTransmittance = lerp(starlightTransmittance, shellTransmittance, shellWeight);
        }
    }

    // Physical Sun disc with Eddington (1926) / Hestroffer & Magnan (1998) limb darkening & subtle inner corona.
    float solarDiscCoverage = 0.0;
    float3 solarRadiance = float3(0.0, 0.0, 0.0);
    if (enableSunDisc && solarLuminosityScale > 0.0) {
        const float angularDistanceRadians =
            2.0 * asin(min(1.0, 0.5 * length(viewDirectionUnit - sunDirectionUnit)));
        if (angularDistanceRadians < 0.14) {
            const float edgeFilterWidthRadians = max(fwidth(angularDistanceRadians), 1.0e-4);
            solarDiscCoverage = 1.0 - smoothstep(
                kSolarAngularRadiusRadians - edgeFilterWidthRadians * 0.6,
                kSolarAngularRadiusRadians + edgeFilterWidthRadians * 0.6,
                angularDistanceRadians
            );

            const float normalizedDiscRadius = min(angularDistanceRadians / kSolarAngularRadiusRadians, 1.0);
            const float cosineEmergenceAngle = sqrt(max(0.0, 1.0 - normalizedDiscRadius * normalizedDiscRadius));
            // Spectral broadband limb-darkening coefficients (Eddington u ~ 0.6; Cox 2000 / Hestroffer & Magnan 1998).
            const float3 limbDarkeningFactor =
                float3(1.0, 1.0, 1.0) - float3(0.50, 0.60, 0.72) * (1.0 - cosineEmergenceAngle);
            const float3 photosphereChromaticity = float3(1.00, 0.96, 0.90);
            const float3 coronaChromaticity = float3(1.00, 0.90, 0.72);

            const float exteriorRadialRatio = max(angularDistanceRadians / kSolarAngularRadiusRadians - 1.0, 0.0);
            const float innerCoronaGlow =
                0.68 * exp(-2.2 * exteriorRadialRatio) +
                0.085 / (1.0 + pow(exteriorRadialRatio * 1.15, 2.3));
            const float coronaAngularWindow = 1.0 - smoothstep(0.045, 0.13, angularDistanceRadians);

            solarRadiance =
                (photosphereChromaticity * limbDarkeningFactor * (solarDiscCoverage * 36.0) +
                 coronaChromaticity * (innerCoronaGlow * coronaAngularWindow * 1.85)) *
                solarLuminosityScale *
                solarTransmittance;
        }
    }

    // Physical daytime sky luminance suppresses starfield contrast naturally (zero stars in bright 1-bar daylight,
    // full crisp stars in vacuum space and twilight/night) while skipping starfield ALU when fully occluded.
    const float skyBackgroundLuminance = dot(skyDomeRadiance, float3(0.2126, 0.7152, 0.0722));
    const float starContrastVisibility = 1.0 / (1.0 + skyBackgroundLuminance * 280.0);
    float3 starfieldRadiance = float3(0.0, 0.0, 0.0);
    if (cameraSubmergenceDepthMeters <= 0.0 && starContrastVisibility > 0.03 && solarDiscCoverage < 0.999) {
        const float3x3 celestialAxes = float3x3(
            skyDomeUniforms.celestialBasisEastOrAxisX.xyz,
            skyDomeUniforms.celestialBasisUpOrAxisY.xyz,
            skyDomeUniforms.celestialBasisSouthOrAxisZ.xyz
        );
        starfieldRadiance = evaluateSiderealStarfield(
            mul(input.unnormalizedViewRay, celestialAxes),
            mul(viewRayRightPerPixel, celestialAxes),
            mul(viewRayDownPerPixel, celestialAxes)
        ) * (starContrastVisibility * (1.0 - solarDiscCoverage)) *
            starlightTransmittance;
    }

    float3 totalLinearRadiance = skyDomeRadiance + solarRadiance + starfieldRadiance;
    if (cameraSubmergenceDepthMeters > 0.0) {
        // Translucent submerged ceiling (e.g. water within or beyond the 8 cm near plane): Snell's window
        // (n_water ~= 1.333, critical cosine ~= 0.661) transmits Beer-Lambert attenuated sky/Sun overhead
        // while oblique rays show bulk submerged scatter with zero starfield void (#127 P2; Pope & Fry 1997).
        const float upwardCosine = saturate(viewDirectionUnit.y);
        const float snellWindowFactor = smoothstep(0.58, 0.74, upwardCosine);
        const float opticalPathMeters = cameraSubmergenceDepthMeters / max(upwardCosine, 0.15);
        const float3 waterTransmittance = exp(-opticalPathMeters * float3(0.42, 0.14, 0.08));
        const float3 refractedSkyAndSun =
            (skyDomeRadiance + solarRadiance) * waterTransmittance +
            submergedBulkRadiance * (float3(1.0, 1.0, 1.0) - waterTransmittance);
        totalLinearRadiance = lerp(
            submergedBulkRadiance,
            max(refractedSkyAndSun, submergedBulkRadiance),
            snellWindowFactor
        );
    }
    const float3 toneMappedLinear = applyAgxToneMapping(totalLinearRadiance, toneMapExposure);
    return float4(encodeLinearToSrgb(toneMappedLinear), 1.0);
}
