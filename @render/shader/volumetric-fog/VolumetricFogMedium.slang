// Cohesive continuous data-driven volumetric fog medium evaluation for Froxel Pass 1 (435 lines):
// - Alduchov & Eskridge (1996) Magnus-Tetens dew-point condensation over rivers, lakes, and cold valleys (#747),
// - Prevailing wind advection (#687) with curl-noise 3D patchy wisps,
// - Bridson et al. (SIGGRAPH 2007) 3D SDF boundary potential deflection & leeward eddy pooling around cliffs (#708),
// - Cave / rock-arch air-interior preservation (Band A 3D SDF > 0) and smooth [400, 600] m handoff into Aerial
//   Perspective (#715). Strictly data-driven with zero hardcoded material or geological entity branches.
// References: Alduchov & Eskridge (1996); Bridson et al. (SIGGRAPH 2007); Koschmieder (1924) (docs/credits.md).
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceClipmapSampling.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "volumetric-fog/VolumetricFogShared.slang"

struct VolumetricFogMediumSample {
    float extinctionPerMeter;
    float3 scatteringAlbedoRgb;
    float dropletDiameterMicrometers;
    float3 chartPointMeters;
    float localGroundElevationMeters;
    float signedDistanceMeters;
    float caveSkyOpennessFactor;
    bool insideBandASignedDistance;
};

// Alduchov & Eskridge (1996) improved Magnus-Tetens dew-point temperature [Celsius] for T in [-40, 50] C.
float evaluateMagnusDewPointCelsius(float airTemperatureCelsius, float relativeHumidityFraction) {
    const float clampedTemperatureCelsius = clamp(airTemperatureCelsius, -40.0, 50.0);
    const float clampedHumidity = clamp(relativeHumidityFraction, 0.02, 1.0);
    const float magnusGamma =
        log(clampedHumidity) + (17.625 * clampedTemperatureCelsius) / (243.04 + clampedTemperatureCelsius);
    return (243.04 * magnusGamma) / max(17.625 - magnusGamma, 1.0e-3);
}

// Samples Band A 3D SDF signed distance scalar at chartPointMeters when inside Band A brick bounds.
bool trySampleBandASignedDistanceMeters(SparseSdfGridUniforms gridUniforms, Sampler3D sparseSdfBrickAtlasTexture,
                                        Texture3D<uint> sparseSdfIndirectionClipmapTexture, float3 chartPointMeters,
                                        out float signedDistanceMetersOut) {
    signedDistanceMetersOut = 32.0;
    if (gridUniforms.activeBrickVerticalBoundsAndLapseRate.z <= 0.5) {
        return false;
    }
    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, chartPointMeters);
    if (carvingEnvelope <= 0.02) {
        return false;
    }
    SparseSdfIndirectionCache indirectionCache = makeEmptySparseSdfIndirectionCache();
    const uint firstRing = resolveFirstCandidateSparseSdfRing(gridUniforms, chartPointMeters);
    const SparseSdfRingQuery ringQuery = sampleSparseSdfBrickPoolCached(
        gridUniforms, sparseSdfBrickAtlasTexture, sparseSdfIndirectionClipmapTexture, chartPointMeters, firstRing,
        indirectionCache);
    if (!ringQuery.valid || ringQuery.slotIndex == sparseSdfBrickUnbakedHeightfieldSentinel) {
        return false;
    }
    if (ringQuery.slotIndex == sparseSdfBrickSolidInteriorSentinel) {
        signedDistanceMetersOut = -4.0;
        return true;
    }
    signedDistanceMetersOut = ringQuery.signedDistanceMeters;
    return true;
}

// Constrain domain-warp displacement tangentially along solid boundaries (v_t = v - n * (n . v)) and redirect
// penetrating wind tangentially along cliffs while pooling mist in leeward eddies (Bridson et al., SIGGRAPH 2007).
void applyBridsonSurfaceNormalDeflection(float3 surfaceNormalUnit, float signedDistanceMeters,
                                         float boundaryThicknessMeters, inout float3 windVelocityInOut,
                                         inout float3 curlPotentialInOut, out float leewardPoolingGainOut) {
    leewardPoolingGainOut = 1.0;
    const float normalizedClearance = saturate(signedDistanceMeters / max(boundaryThicknessMeters, 0.5));
    const float bridsonRamp = normalizedClearance * normalizedClearance * (3.0 - 2.0 * normalizedClearance);
    const float3 tangentialCurlDisplacement =
        curlPotentialInOut - surfaceNormalUnit * dot(surfaceNormalUnit, curlPotentialInOut);
    curlPotentialInOut = lerp(tangentialCurlDisplacement, curlPotentialInOut, bridsonRamp);
    const float windSpeedMetersPerSecond = length(windVelocityInOut);
    if (windSpeedMetersPerSecond > 0.1) {
        const float normalWindComponent = dot(windVelocityInOut, surfaceNormalUnit);
        const float3 tangentialWind = windVelocityInOut - surfaceNormalUnit * min(normalWindComponent, 0.0);
        windVelocityInOut = lerp(tangentialWind, windVelocityInOut, bridsonRamp);
        const float leewardAlignment = saturate(normalWindComponent / windSpeedMetersPerSecond);
        const float windwardAlignment = saturate(-normalWindComponent / windSpeedMetersPerSecond);
        leewardPoolingGainOut =
            1.0 + (0.48 * leewardAlignment - 0.28 * windwardAlignment) * (1.0 - bridsonRamp);
    }
}

void evaluateBridsonBoundaryDeflection(SparseSdfGridUniforms gridUniforms, Sampler3D sparseSdfBrickAtlasTexture,
                                       Texture3D<uint> sparseSdfIndirectionClipmapTexture,
                                       ColumnContextClipmapBuffer columnContextClipmap, bool insideBandA,
                                       bool columnContextActive, float3 chartPointMeters, float groundElevationMeters,
                                       float signedDistanceMeters, inout float3 windVelocityInOut,
                                       inout float3 curlPotentialInOut, out float leewardPoolingGainOut) {
    leewardPoolingGainOut = 1.0;
    const float boundaryThicknessMeters = 8.0;
    if (signedDistanceMeters <= -0.25 || signedDistanceMeters >= boundaryThicknessMeters) {
        return;
    }
    if (insideBandA) {
        const float gradientStepMeters = 1.25;
        float distancePlusX = signedDistanceMeters;
        float distancePlusY = signedDistanceMeters;
        float distancePlusZ = signedDistanceMeters;
        const bool validX = trySampleBandASignedDistanceMeters(
            gridUniforms, sparseSdfBrickAtlasTexture, sparseSdfIndirectionClipmapTexture,
            chartPointMeters + float3(gradientStepMeters, 0.0, 0.0), distancePlusX);
        const bool validY = trySampleBandASignedDistanceMeters(
            gridUniforms, sparseSdfBrickAtlasTexture, sparseSdfIndirectionClipmapTexture,
            chartPointMeters + float3(0.0, gradientStepMeters, 0.0), distancePlusY);
        const bool validZ = trySampleBandASignedDistanceMeters(
            gridUniforms, sparseSdfBrickAtlasTexture, sparseSdfIndirectionClipmapTexture,
            chartPointMeters + float3(0.0, 0.0, gradientStepMeters), distancePlusZ);
        if (validX || validY || validZ) {
            const float3 rawGradient =
                float3(distancePlusX - signedDistanceMeters, distancePlusY - signedDistanceMeters,
                       distancePlusZ - signedDistanceMeters);
            const float gradientLengthSquared = dot(rawGradient, rawGradient);
            if (gradientLengthSquared > 1.0e-6) {
                applyBridsonSurfaceNormalDeflection(rawGradient * rsqrt(gradientLengthSquared), signedDistanceMeters,
                                                    boundaryThicknessMeters, windVelocityInOut, curlPotentialInOut,
                                                    leewardPoolingGainOut);
                return;
            }
        }
    }
    if (columnContextActive) {
        const float slopeStepMeters = 3.0;
        const float2 eastSample = sampleColumnElevationAndSlope(
            gridUniforms, columnContextClipmap, chartPointMeters.xz + float2(slopeStepMeters, 0.0));
        const float2 southSample = sampleColumnElevationAndSlope(
            gridUniforms, columnContextClipmap, chartPointMeters.xz + float2(0.0, slopeStepMeters));
        const float slopeEast = (eastSample.x - groundElevationMeters) * (1.0 / slopeStepMeters);
        const float slopeSouth = (southSample.x - groundElevationMeters) * (1.0 / slopeStepMeters);
        const float3 terrainNormalUnit = normalize(float3(-slopeEast, 1.0, -slopeSouth));
        applyBridsonSurfaceNormalDeflection(terrainNormalUnit, signedDistanceMeters, boundaryThicknessMeters,
                                            windVelocityInOut, curlPotentialInOut, leewardPoolingGainOut);
    }
}

VolumetricFogMediumSample evaluateVolumetricFogMedium(
    PlanetSurfaceUniforms surfaceUniforms, VolumetricFogInjectUniforms injectUniforms,
    SparseSdfGridUniforms gridUniforms, bool columnContextActive, bool sparseSignedDistanceActive,
    bool surfaceClipmapActive, Sampler3D<half4> volumetricCloudShapeTexture,
    Sampler3D<half4> volumetricCloudDetailTexture, Sampler3D sparseSdfBrickAtlasTexture,
    Texture3D<uint> sparseSdfIndirectionClipmapTexture, ColumnContextClipmapBuffer columnContextClipmap,
    Sampler2DArray surfaceLightingClipmapHeightTexture, float3 eyeRelativePointMeters, float eyeDistanceMeters) {
    VolumetricFogMediumSample medium;
    medium.extinctionPerMeter = 0.0;
    medium.scatteringAlbedoRgb = float3(0.94, 0.96, 0.98);
    medium.dropletDiameterMicrometers = injectUniforms.densityAndHandoffParameters.w;
    medium.chartPointMeters =
        reconstructChartCoordinatesFromEyeRelative(eyeRelativePointMeters, surfaceUniforms.eyeMetersAndRadius);
    medium.localGroundElevationMeters = surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.z;
    medium.signedDistanceMeters = 32.0;
    medium.caveSkyOpennessFactor = 1.0;
    medium.insideBandASignedDistance = false;

    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    const float densityMultiplier = injectUniforms.densityAndHandoffParameters.x;
    if (atmospherePressureScale <= 1.0e-4 || densityMultiplier <= 1.0e-4) {
        return medium;
    }

    // Smooth [400, 600] m far-frustum handoff into 8-band spectral Aerial Perspective (#715).
    const float handoffStartMeters = injectUniforms.densityAndHandoffParameters.y;
    const float handoffEndMeters = max(injectUniforms.densityAndHandoffParameters.z, handoffStartMeters + 1.0);
    const float handoffEnvelope = 1.0 - smoothstep(handoffStartMeters, handoffEndMeters, eyeDistanceMeters);
    if (handoffEnvelope <= 1.0e-4) {
        return medium;
    }

    float groundElevationMeters = surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.z;
    float waterSurfaceElevationMeters = groundElevationMeters;
    float waterDepthMeters = 0.0;
    float surfaceWetness = saturate(surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.x * 0.5);
    float columnTemperatureKelvin = max(surfaceUniforms.ambientMoltenSkinParameters.y, 180.0);
    float fluidTemperatureKelvin = columnTemperatureKelvin;
    float2 columnWindDirection = float2(0.0, 0.0);
    bool hasVolatileLiquidWater = false;
    bool hasHighTemperatureThermalFluid = false;

    if (columnContextActive) {
        const SparseSdfToroidalCornerQuery corners =
            resolveToroidalClipmapCorners(gridUniforms, medium.chartPointMeters.xz);
        const float4 elevationAndWater = blendColumnFloat4Field(columnContextClipmap, corners, 0u);
        const float4 axesChartVectors = blendColumnFloat4Field(columnContextClipmap, corners, 16u);
        const float4 tectonicAndClimate = blendColumnFloat4Field(columnContextClipmap, corners, 32u);
        const float4 surficialThicknesses = blendColumnFloat4Field(columnContextClipmap, corners, 48u);
        const float4 fluidWetnessDepthAndTemperature = blendColumnFloat4Field(columnContextClipmap, corners, 144u);
        const uint packedMetadata = loadColumnPackedMetadataFromBuffer(columnContextClipmap, corners.index00);
        const uint columnFlags = (packedMetadata >> 24u) & sparseSdfColumnFlagsBitMask;

        groundElevationMeters = elevationAndWater.x;
        waterSurfaceElevationMeters = elevationAndWater.z;
        waterDepthMeters = max(fluidWetnessDepthAndTemperature.y, 0.0);
        surfaceWetness = saturate(max(surficialThicknesses.w, fluidWetnessDepthAndTemperature.x));
        if (tectonicAndClimate.z > 50.0) {
            columnTemperatureKelvin = tectonicAndClimate.z;
        }
        fluidTemperatureKelvin =
            fluidWetnessDepthAndTemperature.w > 50.0 ? fluidWetnessDepthAndTemperature.w : columnTemperatureKelvin;
        columnWindDirection = axesChartVectors.zw;
        const bool isOpaqueFluid = (columnFlags & sparseSdfColumnFlagIsOpaqueFluid) != 0u;
        const bool isConsolidatedIce = (columnFlags & sparseSdfColumnFlagConsolidatedSeaIce) != 0u;
        const bool isMoltenPlate = (columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u;
        hasVolatileLiquidWater =
            waterDepthMeters > 0.02 && !isOpaqueFluid && !isConsolidatedIce &&
            fluidTemperatureKelvin > 270.0 && fluidTemperatureKelvin < 385.0;
        hasHighTemperatureThermalFluid = isMoltenPlate || fluidTemperatureKelvin > 480.0;
    } else if (surfaceClipmapActive) {
        bool validClipmap = false;
        float unusedSpacingMeters = 0.0;
        const float4 clipmapSample = sampleHeightAndEmissionClipmap(
            surfaceLightingClipmapHeightTexture, surfaceUniforms.surfaceClipmap, medium.chartPointMeters.xz, 0,
            validClipmap, unusedSpacingMeters);
        if (validClipmap) {
            groundElevationMeters = clipmapSample.r;
        }
    }
    medium.localGroundElevationMeters = groundElevationMeters;

    // Band A 3D SDF check: exclude solid rock interiors while preserving caves and arches (signedDistance > 0).
    float terrainAirMask = 1.0;
    float signedDistanceMeters = medium.chartPointMeters.y - groundElevationMeters;
    if (sparseSignedDistanceActive) {
        float sampledSignedDistanceMeters = 32.0;
        if (trySampleBandASignedDistanceMeters(gridUniforms, sparseSdfBrickAtlasTexture,
                                               sparseSdfIndirectionClipmapTexture, medium.chartPointMeters,
                                               sampledSignedDistanceMeters)) {
            medium.insideBandASignedDistance = true;
            signedDistanceMeters = sampledSignedDistanceMeters;
            terrainAirMask = smoothstep(-0.25, 0.25, signedDistanceMeters);
            // Probe 4 m overhead inside Band A to attenuate outdoor sky-dome scatter inside caves and under arches.
            float overheadSignedDistanceMeters = 4.0;
            if (trySampleBandASignedDistanceMeters(gridUniforms, sparseSdfBrickAtlasTexture,
                                                   sparseSdfIndirectionClipmapTexture,
                                                   medium.chartPointMeters + float3(0.0, 4.0, 0.0),
                                                   overheadSignedDistanceMeters)) {
                medium.caveSkyOpennessFactor = smoothstep(-0.5, 2.5, overheadSignedDistanceMeters);
            }
        }
    }
    if (!medium.insideBandASignedDistance) {
        terrainAirMask = smoothstep(-1.5, 0.5, medium.chartPointMeters.y - groundElevationMeters);
    }
    medium.signedDistanceMeters = signedDistanceMeters;
    if (terrainAirMask <= 1.0e-4) {
        return medium;
    }

    // Alduchov & Eskridge (1996) Magnus-Tetens dew-point condensation over rivers, lakes, and cold basins (#747).
    const float effectiveSurfaceElevationMeters =
        hasVolatileLiquidWater ? max(groundElevationMeters, waterSurfaceElevationMeters) : groundElevationMeters;
    const float heightAboveSurfaceMeters = max(medium.chartPointMeters.y - effectiveSurfaceElevationMeters, 0.0);
    const float rawValleyScaleHeightMeters = surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.w;
    const bool hasValleyHaze = rawValleyScaleHeightMeters > 1.0;
    const float climaticMoisture = saturate(surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.x);
    const float climaticAridity = saturate(surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.y);
    const float climaticLoading = max(climaticMoisture, climaticAridity);
    const float planetaryGroundFogExtinction =
        max(surfaceUniforms.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.w, 0.0);
    const float planetaryGroundFogScaleHeightMeters =
        max(surfaceUniforms.atmosphericOptics.groundFogAlbedoAndScaleHeightMeters.w, 25.0);
    const float planetaryMieOpticalDepth = max(
        max(surfaceUniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.x,
            surfaceUniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.y),
        surfaceUniforms.atmosphericOptics.mieOpticalDepthAndMultiScatterWeight.z);
    const float sampleAltitudeAboveDatumMeters = max(medium.chartPointMeters.y, 0.0);
    const float troposphereAltitudeEnvelope = 1.0 - smoothstep(2500.0, 6500.0, sampleAltitudeAboveDatumMeters);
    const bool hasMieBoundaryAerosol =
        (columnContextActive || surfaceClipmapActive) && planetaryMieOpticalDepth > 1.0e-4 &&
        troposphereAltitudeEnvelope > 1.0e-4;
    const bool hasAnyParticulateSource =
        hasVolatileLiquidWater || hasHighTemperatureThermalFluid || (surfaceWetness > 0.03) ||
        (hasValleyHaze && climaticLoading > 0.02) || hasMieBoundaryAerosol ||
        (planetaryGroundFogExtinction > 1.0e-7);
    if (!hasAnyParticulateSource) {
        return medium;
    }

    const float lapseRateKelvinPerMeter =
        gridUniforms.activeBrickVerticalBoundsAndLapseRate.w > 1.0e-5
            ? gridUniforms.activeBrickVerticalBoundsAndLapseRate.w
            : 0.0065;
    const float thermalCycleActive = surfaceUniforms.surfaceThermalCycleCryosphere.w > 0.5 ? 1.0 : 0.0;
    const float diurnalTemperatureShiftKelvin =
        (surfaceUniforms.surfaceThermalCycleOffsetsKelvin.x + surfaceUniforms.surfaceThermalCycleOffsetsKelvin.y) *
        thermalCycleActive;
    const float valleyFloorMeters = surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.z;
    const float valleyScaleHeightMeters = max(rawValleyScaleHeightMeters, 60.0);
    const float heightAboveValleyFloorMeters = max(medium.chartPointMeters.y - valleyFloorMeters, 0.0);
    const float valleyPoolProfile =
        hasValleyHaze ? exp(-heightAboveValleyFloorMeters / max(valleyScaleHeightMeters * 0.45, 28.0)) : 0.0;

    const float sunCosineElevation = clamp(surfaceUniforms.localSunAndCellsPerSide.y, -1.0, 1.0);
    const float nocturnalRadiativeCoolingWeight = 1.0 - smoothstep(-0.04, 0.28, sunCosineElevation);
    const float coldAirInversionKelvin =
        (2.4 + 3.2 * nocturnalRadiativeCoolingWeight) * valleyPoolProfile *
        saturate(surfaceUniforms.localWindAndShelterParameters.w + 0.25);
    const float localAirTemperatureKelvin =
        columnTemperatureKelvin + diurnalTemperatureShiftKelvin - lapseRateKelvinPerMeter * heightAboveSurfaceMeters -
        coldAirInversionKelvin;

    const float atmosphericPresence = smoothstep(0.0, 0.35, atmospherePressureScale);
    const float waterEvaporationPlume =
        hasVolatileLiquidWater ? exp(-heightAboveSurfaceMeters / 16.0) : 0.0;
    const float warmWaterSteamBoost =
        hasVolatileLiquidWater ? saturate((fluidTemperatureKelvin - localAirTemperatureKelvin) * 0.12) * 0.18 : 0.0;
    const float wetBankHumidityBoost = surfaceWetness * exp(-heightAboveSurfaceMeters / 22.0) * 0.22;
    const float baseMoistureHumidity = hasValleyHaze ? (0.34 + 0.46 * climaticMoisture - 0.32 * climaticAridity) : 0.05;
    const float relativeHumidity = saturate(
        baseMoistureHumidity + waterEvaporationPlume * (0.62 + warmWaterSteamBoost) + wetBankHumidityBoost +
        0.10 * valleyPoolProfile * climaticMoisture);

    const float airTemperatureCelsius = localAirTemperatureKelvin - 273.15;
    const float clampedMagnusTemperatureCelsius = clamp(airTemperatureCelsius, -40.0, 50.0);
    const float dewPointCelsius = evaluateMagnusDewPointCelsius(clampedMagnusTemperatureCelsius, relativeHumidity);
    const float dewPointDepressionKelvin = max(clampedMagnusTemperatureCelsius - dewPointCelsius, 0.0);
    // Alduchov & Eskridge (1996) validity floor is -40 C (saturation vapor pressure < 0.19 hPa); taper liquid-droplet
    // condensation smoothly to zero below -40 C so dry cryogenic/polar worlds never fabricate liquid fog.
    const float liquidCondensationTemperatureGate = smoothstep(-42.0, -34.0, airTemperatureCelsius);
    const float moistureSourceGate =
        saturate(waterEvaporationPlume * 2.0 + wetBankHumidityBoost * 3.0 + (hasValleyHaze ? climaticMoisture : 0.0));
    const float dewPointCondensationFactor =
        (1.0 - smoothstep(0.0, 3.8, dewPointDepressionKelvin)) * moistureSourceGate * liquidCondensationTemperatureGate;

    // Wind advection (#687) + Bridson (2007) 3D SDF obstacle deflection (#708) + 3D curl-noise patchy wisps.
    // Skip expensive 3D curl-noise & SDF boundary gradient fetches on clear-air high-altitude froxels with zero
    // local condensation, valley haze, ground fog, or thermal steam.
    const bool hasHeterogeneousNearGroundFog =
        (dewPointCondensationFactor > 1.0e-3) ||
        (hasValleyHaze && (columnContextActive || surfaceClipmapActive) && climaticLoading > 0.02 &&
         valleyPoolProfile > 0.02) ||
        (planetaryGroundFogExtinction > 1.0e-7 && heightAboveSurfaceMeters < 220.0) ||
        (hasHighTemperatureThermalFluid && heightAboveSurfaceMeters < 120.0);
    float leewardPoolingGain = 1.0;
    float wispModulation = 1.0;
    if (hasHeterogeneousNearGroundFog) {
        float2 horizontalWind = surfaceUniforms.localWindAndShelterParameters.xy;
        if (dot(horizontalWind, horizontalWind) < 0.04) {
            horizontalWind = columnWindDirection * 3.5;
        }
        float3 windVelocityMetersPerSecond = float3(horizontalWind.x, 0.0, horizontalWind.y);
        const float elapsedSeconds = surfaceUniforms.solarIrradianceAndLightingOptions.y;
        const float3 worldAnchorOffsetMeters =
            float3(float(gridUniforms.anchorWorldWholeMetersAndSeedLow.x & 1023),
                   float(gridUniforms.anchorWorldWholeMetersAndSeedLow.y & 1023),
                   float(gridUniforms.anchorWorldWholeMetersAndSeedLow.z & 1023)) +
            gridUniforms.anchorWorldFractionAndSeedHigh.xyz;
        const float3 worldLockedPositionMeters = medium.chartPointMeters + worldAnchorOffsetMeters;

        const float3 baseAdvectedMacroPosition =
            worldLockedPositionMeters - windVelocityMetersPerSecond * (elapsedSeconds * 0.45);
        // Sample the cache-resident 32^3 periodic detail volume for smooth low-frequency curl potential (2.1 m texel
        // spacing at 1/68 m), reserving the larger 128^3 Perlin-Worley shape volume for a single billow fetch.
        float3 curlPotential =
            float3(volumetricCloudDetailTexture.SampleLevel(baseAdvectedMacroPosition * (1.0 / 68.0), 0.0).rgb) * 2.0 -
            float3(1.0, 1.0, 1.0);
        if (medium.insideBandASignedDistance || columnContextActive) {
            evaluateBridsonBoundaryDeflection(gridUniforms, sparseSdfBrickAtlasTexture,
                                              sparseSdfIndirectionClipmapTexture, columnContextClipmap,
                                              medium.insideBandASignedDistance, columnContextActive,
                                              medium.chartPointMeters, groundElevationMeters, signedDistanceMeters,
                                              windVelocityMetersPerSecond, curlPotential, leewardPoolingGain);
        }

        const float3 deflectedPositionMeters =
            worldLockedPositionMeters - windVelocityMetersPerSecond * (elapsedSeconds * 0.55) + curlPotential * 9.5;
        const half2 macroBillowAndOctave =
            volumetricCloudShapeTexture.SampleLevel(deflectedPositionMeters * (1.0 / 46.0), 0.0).rg;
        const float macroBillow = float(macroBillowAndOctave.r);
        // Beyond 160 m, 15 m filaments fall below froxel Nyquist frequency; blend smoothly to the shape volume's
        // second Worley octave to prevent distant temporal shimmering and save a 3D fetch on far slices.
        const float nearFilamentWeight = 1.0 - smoothstep(110.0, 160.0, eyeDistanceMeters);
        float fineCurlFilament = float(macroBillowAndOctave.g);
        if (nearFilamentWeight > 1.0e-3) {
            const float sampledFineFilament =
                float(volumetricCloudDetailTexture.SampleLevel(
                    (deflectedPositionMeters + float3(0.0, elapsedSeconds * 0.35, 0.0)) * (1.0 / 15.0), 0.0).g);
            fineCurlFilament = lerp(fineCurlFilament, sampledFineFilament, nearFilamentWeight);
        }
        wispModulation =
            saturate(lerp(0.32, 1.38, smoothstep(0.18, 0.84, macroBillow * 0.68 + fineCurlFilament * 0.32)));
    }

    // Combine condensation fog over rivers/valleys, local valley mist (handed off cleanly from SurfaceValleyHaze at
    // [400, 600] m), physical dimensional tropospheric Mie aerosols (tau_mie / H_mie without double-counting clear sky),
    // patchy near-ground fog wisps on dense foggy atmospheres, and high-temperature thermal steam.
    const float riverAndValleyCondensationExtinction =
        (0.0085 * dewPointCondensationFactor * (0.45 + 0.55 * waterEvaporationPlume + 0.40 * valleyPoolProfile)) *
        leewardPoolingGain;
    const float subtleBoundaryMistExtinction =
        (hasValleyHaze && (columnContextActive || surfaceClipmapActive) && climaticLoading > 0.02)
            ? (lerp(0.00022, 0.00125, climaticLoading) * valleyPoolProfile * (0.65 + 0.35 * leewardPoolingGain))
            : 0.0;
    // Exact dimensional sea-level tropospheric Mie aerosol extinction [1/m] = tau_mie / H_mie (strictly zero on
    // particle-free pure CO2 and in low orbit; ~1e-5 / m on clear Earth so clear sky stays unperturbed while bright
    // close-range local light beams remain physically scatterable).
    const float densityScaleHeightMeters = max(surfaceUniforms.solarIrradianceAndLightingOptions.w, 1000.0);
    const float mieScaleHeightMeters = max(densityScaleHeightMeters * 0.14, 600.0);
    const float mieBoundaryLayerExtinction =
        hasMieBoundaryAerosol
            ? (min(planetaryMieOpticalDepth / mieScaleHeightMeters, 1.2e-4) *
               exp(-heightAboveSurfaceMeters / 450.0) * troposphereAltitudeEnvelope * 0.5 *
               (0.75 + 0.25 * leewardPoolingGain))
            : 0.0;
    const float groundFogLayerExtinction =
        (planetaryGroundFogExtinction > 1.0e-7 && (columnContextActive || surfaceClipmapActive))
            ? (min(planetaryGroundFogExtinction * 0.25, 0.0025) * exp(-heightAboveSurfaceMeters / 55.0) *
               exp(-sampleAltitudeAboveDatumMeters / planetaryGroundFogScaleHeightMeters))
            : 0.0;
    const float thermalSteamExtinction =
        hasHighTemperatureThermalFluid ? (0.0038 * exp(-heightAboveSurfaceMeters / 26.0)) : 0.0;
    const float rawExtinctionPerMeter =
        (riverAndValleyCondensationExtinction * wispModulation +
         max(subtleBoundaryMistExtinction, mieBoundaryLayerExtinction) * lerp(0.72, 1.25, wispModulation) +
         groundFogLayerExtinction * lerp(0.78, 1.22, wispModulation) +
         thermalSteamExtinction * wispModulation) *
        atmosphericPresence * terrainAirMask * handoffEnvelope * densityMultiplier;

    medium.extinctionPerMeter = min(rawExtinctionPerMeter, 0.065);
    const float3 humidDropletAlbedo = float3(0.93, 0.96, 0.99);
    const float3 aridAerosolAlbedo = float3(0.90, 0.76, 0.60);
    const float3 localMediaAlbedo = lerp(humidDropletAlbedo, aridAerosolAlbedo, climaticAridity * (1.0 - waterEvaporationPlume));
    const float3 planetaryGroundFogAlbedo =
        max(surfaceUniforms.atmosphericOptics.groundFogAlbedoAndScaleHeightMeters.xyz, float3(0.15, 0.15, 0.15));
    const float groundFogAlbedoWeight = saturate(
        groundFogLayerExtinction /
        max(riverAndValleyCondensationExtinction + max(subtleBoundaryMistExtinction, mieBoundaryLayerExtinction) +
                groundFogLayerExtinction + thermalSteamExtinction,
            1.0e-7));
    medium.scatteringAlbedoRgb = lerp(localMediaAlbedo, planetaryGroundFogAlbedo, groundFogAlbedoWeight);
    medium.dropletDiameterMicrometers =
        lerp(lerp(11.0, 16.0, dewPointCondensationFactor), 6.5, climaticAridity * (1.0 - waterEvaporationPlume));
    return medium;
}
