// Physical Sun disc with Eddington (1926) / Hestroffer & Magnan (1998) / Cox (2000) broadband limb darkening
// at true 1 AU angular diameter (~0.533 deg), atmospheric optical-depth-gated Rayleigh (1871) & Mie
// (Henyey & Greenstein 1941; Nishita et al. 1993; Bruneton & Neyret 2008) sky dome, deterministic isotropic
// sidereal starfield locked to the inertial celestial frame, submerged Snell-window / bulk fluid
// near-plane coverage (Pope & Fry 1997), and Troy Sobotka (2023) 16.5 EV AgX tone mapping (427 lines).
#include "simulation/PhaseEquilibriumCommon.slang"
#include "world/PhysicalBlackbodyCommon.slang"

struct SkyDomeUniforms {
    float4x4 cameraRelativeInverseViewProjection;
    float4 sunDirectionAndSolarScale;
    float4 celestialBasisEastOrAxisX;
    float4 celestialBasisUpOrAxisY;
    float4 celestialBasisSouthOrAxisZ;
    float4 atmosphereAndExposure;
    float4 skyAmbientIrradiance;
    float4 sunDirectIrradiance;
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

static const float kPi = 3.14159265358979323846;
static const float kHalfPi = 1.57079632679489661923;
static const float kQuarterPi = 0.78539816339744830962;
static const float kDegreesPerRadian = 57.2957795130823208768;
static const float kRadiansPerDegree = 0.01745329251994329577;
// IAU 2015 nominal solar radius R_sun = 6.957e8 m at 1 AU = 1.495978707e11 m -> angular radius 0.26645 deg (diameter 0.5329 deg).
static const float kSolarAngularRadiusRadians = 0.00465047;

struct SkyDomeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 unnormalizedViewRay : TEXCOORD0;
};

struct CubeFaceProjection {
    uint faceIdentifier;
    float2 equalAngleCoordinates;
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
    const float3 rayleighOpticalDepth = float3(0.04872, 0.11340, 0.27804) * atmosphericColumnScale;
    const float3 mieOpticalDepth = float3(0.01968, 0.02400, 0.02976) * atmosphericColumnScale;
    const float3 ozoneOpticalDepth = float3(0.02200, 0.03600, 0.00200) * atmosphericColumnScale;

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
    const float mieAsymmetry = 0.74;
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

// Deterministic lattice hash returning three independent uniform values in [0, 1).
float3 hashVectorToUnitTriple(float3 inputCoordinates) {
    float3 scrambled = frac(inputCoordinates * float3(0.1031, 0.1030, 0.0973));
    scrambled += dot(scrambled, scrambled.yxz + 33.33);
    return frac((scrambled.xxy + scrambled.yxx) * scrambled.zyx);
}

// Shared equal-angle cube-face projection evaluated once per sky pixel for all starfield layers.
CubeFaceProjection projectCelestialDirectionToCubeFace(float3 celestialDirectionUnit) {
    const float3 absoluteComponents = abs(celestialDirectionUnit);
    CubeFaceProjection projection;
    float2 tangentPlaneCoordinates = float2(0.0, 0.0);
    if (absoluteComponents.x >= absoluteComponents.y && absoluteComponents.x >= absoluteComponents.z) {
        const float axisSign = (celestialDirectionUnit.x >= 0.0) ? 1.0 : -1.0;
        projection.faceIdentifier = (axisSign > 0.0) ? 0u : 1u;
        tangentPlaneCoordinates =
            float2(-axisSign * celestialDirectionUnit.z, celestialDirectionUnit.y) / max(absoluteComponents.x, 1.0e-5);
    } else if (absoluteComponents.y >= absoluteComponents.x && absoluteComponents.y >= absoluteComponents.z) {
        const float axisSign = (celestialDirectionUnit.y >= 0.0) ? 1.0 : -1.0;
        projection.faceIdentifier = (axisSign > 0.0) ? 2u : 3u;
        tangentPlaneCoordinates =
            float2(celestialDirectionUnit.x, -axisSign * celestialDirectionUnit.z) / max(absoluteComponents.y, 1.0e-5);
    } else {
        const float axisSign = (celestialDirectionUnit.z >= 0.0) ? 1.0 : -1.0;
        projection.faceIdentifier = (axisSign > 0.0) ? 4u : 5u;
        tangentPlaneCoordinates =
            float2(axisSign * celestialDirectionUnit.x, celestialDirectionUnit.y) / max(absoluteComponents.z, 1.0e-5);
    }
    projection.equalAngleCoordinates = (atan(tangentPlaneCoordinates) / kQuarterPi) * 0.5 + 0.5;
    return projection;
}

float3 reconstructUnitDirectionFromCubeFace(uint faceIdentifier, float2 equalAngleCoordinates) {
    const float2 tangentCoordinates = tan((equalAngleCoordinates * 2.0 - 1.0) * kQuarterPi);
    if (faceIdentifier == 0u) {
        return normalize(float3(1.0, tangentCoordinates.y, -tangentCoordinates.x));
    }
    if (faceIdentifier == 1u) {
        return normalize(float3(-1.0, tangentCoordinates.y, tangentCoordinates.x));
    }
    if (faceIdentifier == 2u) {
        return normalize(float3(tangentCoordinates.x, 1.0, -tangentCoordinates.y));
    }
    if (faceIdentifier == 3u) {
        return normalize(float3(tangentCoordinates.x, -1.0, tangentCoordinates.y));
    }
    if (faceIdentifier == 4u) {
        return normalize(float3(tangentCoordinates.x, tangentCoordinates.y, 1.0));
    }
    return normalize(float3(-tangentCoordinates.x, tangentCoordinates.y, -1.0));
}

// Isotropic spherical sidereal starfield layer: early-outs after a single hash on ~94% empty cells
// and evaluates exact 3D spherical angular distance so stars remain perfectly circular in every corner.
float3 evaluateSiderealStarLayer(
    float3 celestialDirectionUnit,
    CubeFaceProjection faceProjection,
    float pixelAngularFootprintRadians,
    float cellsPerCubeFace,
    float cellOccupancyProbability,
    float peakStarRadiance,
    float layerSeedOffset
) {
    const float2 scaledGridPosition = faceProjection.equalAngleCoordinates * cellsPerCubeFace;
    const float2 cellCoordinate = floor(scaledGridPosition);

    const float3 primaryHash =
        hashVectorToUnitTriple(float3(cellCoordinate, float(faceProjection.faceIdentifier) + layerSeedOffset));
    if (primaryHash.x >= cellOccupancyProbability) {
        return float3(0.0, 0.0, 0.0);
    }

    const float2 starCenterInCell = float2(0.22, 0.22) + float2(0.56, 0.56) * primaryHash.yz;
    const float2 starEqualAngleCoordinates = (cellCoordinate + starCenterInCell) / cellsPerCubeFace;
    const float3 starDirectionUnit =
        reconstructUnitDirectionFromCubeFace(faceProjection.faceIdentifier, starEqualAngleCoordinates);
    // Exact small-angle chord distance (error < 0.002% within a cell) without transcendental asin().
    const float angularSeparationRadians = length(celestialDirectionUnit - starDirectionUnit);

    const float cellAngularWidthRadians = kHalfPi / cellsPerCubeFace;
    const float starSigmaRadians =
        min(max(pixelAngularFootprintRadians * 0.35, 0.00028), cellAngularWidthRadians * 0.075);
    const float normalizedRadialDistance = angularSeparationRadians / max(starSigmaRadians, 1.0e-5);
    if (normalizedRadialDistance > 4.2) {
        return float3(0.0, 0.0, 0.0);
    }
    const float spotProfile = exp(-0.5 * normalizedRadialDistance * normalizedRadialDistance);

    const float3 secondaryHash =
        hashVectorToUnitTriple(float3(cellCoordinate + 19.0, float(faceProjection.faceIdentifier) + layerSeedOffset + 11.0));
    const float magnitudeScale = pow(secondaryHash.x, 2.6);
    const float spectralClassSample = secondaryHash.y;
    float3 spectralTint = float3(1.00, 0.98, 0.95);
    if (spectralClassSample < 0.22) {
        spectralTint = lerp(float3(0.70, 0.83, 1.00), float3(0.88, 0.94, 1.00), spectralClassSample / 0.22);
    } else if (spectralClassSample > 0.65) {
        spectralTint = lerp(float3(1.00, 0.94, 0.84), float3(1.00, 0.76, 0.54), (spectralClassSample - 0.65) / 0.35);
    }
    return spectralTint * (spotProfile * magnitudeScale * peakStarRadiance);
}

// Exact AgX (16.5 EV) hue-preserving tone mapping matching ContinuumSurface.frag.slang (Troy Sobotka 2023).
float3 evaluateAgxContrastCurve(float3 logEncodedColor) {
    const float3 squared = logEncodedColor * logEncodedColor;
    const float3 fourthPower = squared * squared;
    return 15.5 * fourthPower * squared
         - 40.14 * fourthPower * logEncodedColor
         + 31.96 * fourthPower
         - 6.868 * squared * logEncodedColor
         + 0.4298 * squared
         + 0.1191 * logEncodedColor
         - 0.00232;
}

float3 applyAgxToneMapping(float3 linearRadiance, float exposureScale) {
    const float3x3 srgbToRec2020Matrix = float3x3(
        0.6274, 0.3293, 0.0433,
        0.0691, 0.9195, 0.0113,
        0.0164, 0.0880, 0.8956
    );
    const float3x3 rec2020ToSrgbMatrix = float3x3(
        1.6605, -0.5876, -0.0728,
        -0.1246, 1.1329, -0.0083,
        -0.0182, -0.1006, 1.1187
    );
    const float3x3 agxInsetMatrix = float3x3(
        0.856627153315983, 0.0951212405381588, 0.0482516061458583,
        0.137318972929847, 0.761241990602591,  0.101439036467562,
        0.11189821299995,  0.0767994186031903, 0.811302368396859
    );
    const float3x3 agxOutsetMatrix = float3x3(
        1.1271005818144368, -0.11060664309660323, -0.016493938717834573,
        -0.1413297634984383, 1.157823702216272,   -0.016493938717834257,
        -0.14132976349843826, -0.11060664309660294, 1.2519364065950405
    );
    const float minimumExposureValue = -12.47393;
    const float maximumExposureValue = 4.026069;

    float3 workingColor = max(linearRadiance * exposureScale, float3(0.0, 0.0, 0.0));
    workingColor = mul(srgbToRec2020Matrix, workingColor);
    workingColor = mul(agxInsetMatrix, workingColor);
    workingColor = max(workingColor, float3(1.0e-10, 1.0e-10, 1.0e-10));
    workingColor = log2(workingColor);
    workingColor = saturate((workingColor - minimumExposureValue) / (maximumExposureValue - minimumExposureValue));
    workingColor = evaluateAgxContrastCurve(workingColor);
    workingColor = mul(agxOutsetMatrix, workingColor);
    workingColor = pow(max(workingColor, float3(0.0, 0.0, 0.0)), float3(2.2, 2.2, 2.2));
    workingColor = mul(rec2020ToSrgbMatrix, workingColor);
    return saturate(workingColor);
}

float3 encodeLinearToSrgb(float3 linearColor) {
    const float3 lowSegment = linearColor * 12.92;
    const float3 highSegment =
        1.055 * pow(max(linearColor, float3(0.0, 0.0, 0.0)), float3(1.0 / 2.4, 1.0 / 2.4, 1.0 / 2.4)) - 0.055;
    return select(linearColor <= 0.0031308, lowSegment, highSegment);
}

[shader("fragment")]
float4 fsMain(SkyDomeVertexOutput input) : SV_Target {
    const float3 viewDirectionUnit = normalize(input.unnormalizedViewRay);
    const float3 sunDirectionUnit = normalize(skyDomeUniforms.sunDirectionAndSolarScale.xyz);
    const float solarLuminosityScale = max(skyDomeUniforms.sunDirectionAndSolarScale.w, 0.0);
    const float atmosphericColumnScale = max(skyDomeUniforms.atmosphereAndExposure.x, 0.0);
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

    const float pixelAngularFootprintRadians =
        max(max(length(ddx(viewDirectionUnit)), length(ddy(viewDirectionUnit))), 1.0e-4);

    float3 solarTransmittance = float3(1.0, 1.0, 1.0);
    float3 starlightTransmittance = float3(1.0, 1.0, 1.0);
    float3 skyDomeRadiance = float3(0.0, 0.0, 0.0);
    if (!isOrbitalGlobeView && atmosphericColumnScale > 1.0e-5) {
        skyDomeRadiance = evaluateAtmosphericSkyRadiance(
            viewDirectionUnit,
            sunDirectionUnit,
            atmosphericColumnScale,
            solarLuminosityScale,
            solarTransmittance,
            starlightTransmittance
        );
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
        const float3 celestialDirectionUnit = normalize(
            skyDomeUniforms.celestialBasisEastOrAxisX.xyz * viewDirectionUnit.x +
            skyDomeUniforms.celestialBasisUpOrAxisY.xyz * viewDirectionUnit.y +
            skyDomeUniforms.celestialBasisSouthOrAxisZ.xyz * viewDirectionUnit.z
        );
        const CubeFaceProjection sharedFaceProjection = projectCelestialDirectionToCubeFace(celestialDirectionUnit);
        const float3 brightStarLayer = evaluateSiderealStarLayer(
            celestialDirectionUnit,
            sharedFaceProjection,
            pixelAngularFootprintRadians,
            64.0,
            0.065,
            0.65,
            0.0
        );
        const float3 faintStarLayer = evaluateSiderealStarLayer(
            celestialDirectionUnit,
            sharedFaceProjection,
            pixelAngularFootprintRadians,
            136.0,
            0.050,
            0.22,
            37.0
        );
        starfieldRadiance =
            (brightStarLayer + faintStarLayer) *
            (starContrastVisibility * (1.0 - solarDiscCoverage)) *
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
