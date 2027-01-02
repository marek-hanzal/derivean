// Shared std140 GPU uniform schemas, domain coordinate transforms, and exact FP32 nearest/bilinear/cubic B-spline
// grid samplers for the layered GPU meso-scale surface evolution pipeline in @render. Strictly physical-geometric
// mechanisms — zero named geological entities or per-material branches. Strictly <= 250 lines.
#pragma once

static const uint mesoEvolutionFineDimension = 2048u;
static const uint mesoEvolutionCoarseDimension = 512u;

static const uint mesoHydraulicModeGeneralRecipe = 0u;
static const uint mesoHydraulicModeDendriticCrest = 1u;
static const uint mesoHydraulicModeDiffusiveUpland = 2u;
static const uint mesoHydraulicModeSteppedBlock = 3u;
static const uint mesoHydraulicModeConcentricRimCone = 4u;

// Matches C++ MesoTectonicStratigraphyUniforms (208 bytes, 13 x 16B std140).
struct MesoTectonicStratigraphyUniforms {
    uint4 passModeDimensionSeedAndFlags;
    float4 domainSpanHalfExtentAndWeights;
    float4 tectonicBaseSlopeAndAmplitude;
    float4 tectonicBasinAndFault;
    float4 tectonicTiltAndTrough;
    float4 coastalShelfAndPromontory;
    float4 stratigraphyHardnessAndThickness;
    float4 stratigraphyDipLateralAndCaprock;
    float4 basinFloorAndSandSupply;
    float4 duneWavelengthAndWaterDatum;
    float4 structuralDomeAndPoljeParameters;
    float4 worldOriginAndPlanetaryFlags;
    float4 planetaryImpactAndDipParameters;
};

// Matches C++ MesoHydraulicThermalUniforms (144 bytes, 9 x 16B std140).
struct MesoHydraulicThermalUniforms {
    uint4 passModeDimensionRegimeAndIteration;
    float4 cellSpacingAndOperatorWeights;
    float4 hydraulicRatesAndDeposition;
    float4 hydraulicChannelAndLimits;
    float4 hydraulicSlopeGatesAndWaterGrade;
    float4 thermalParameters;
    float4 troughAxisAndSeed;
    float4 worldOriginAndPlanetaryFlags;
    float4 planetaryModulationParameters;
};

// Matches C++ MesoTransportOperatorUniforms (144 bytes, 9 x 16B std140).
struct MesoTransportOperatorUniforms {
    uint4 passModeDimensionIterationAndSeed;
    float4 cellSpacingDomainAndWeights;
    float4 glacialParameters;
    float4 aeolianWindAndSupply;
    float4 aeolianDuneAndSlipFace;
    float4 coastalWaterAndWaves;
    float4 coastalAbrasionAndDrift;
    float4 worldOriginAndPlanetaryFlags;
    float4 planetaryTransportModulators;
};

// Matches C++ MesoExtendedOperatorUniforms (208 bytes, 13 x 16B std140).
struct MesoExtendedOperatorUniforms {
    uint4 passModeDimensionIterationAndSeed;
    float4 cellSpacingDomainWeightAndFlags;
    float4 effusiveSourceAndFissure;
    float4 effusiveRheologyAndCooling;
    float4 tephraDepthWindAndDispersion;
    float4 karstHardnessAndFractures;
    float4 karstDolineTowerAndPolje;
    float4 landslideThresholdsAndRunout;
    uint4 landslideSeedAndCounts;
    float4 cryogenicElevationAndStrengths;
    float4 exfoliationStrengthSpacingAndHardness;
    float4 worldOriginAndPlanetaryFlags;
    float4 planetaryExtendedModulators;
};

// Matches C++ MesoMaskFinalizeUniforms (96 bytes, 6 x 16B std140).
struct MesoMaskFinalizeUniforms {
    uint4 gridDimensionRegimeSeedAndFlags;
    float4 domainAndWaterSurface;
    float4 troughAndShelfGeometry;
    float4 materialNormalizationScales;
    float4 extendedNormalizationScales;
    float4 worldOriginAndPlanetaryFlags;
};

float2 domainHorizontalToGridNormalized(float2 domainHorizontalMeters, float domainSpanMeters) {
    const float safeSpanMeters = max(domainSpanMeters, 100.0);
    const float halfExtentMeters = safeSpanMeters * 0.5;
    return (domainHorizontalMeters + float2(halfExtentMeters, halfExtentMeters)) * (1.0 / safeSpanMeters);
}

float2 gridNormalizedToDomainHorizontal(float2 normalizedCoordinates, float domainSpanMeters) {
    const float safeSpanMeters = max(domainSpanMeters, 100.0);
    const float halfExtentMeters = safeSpanMeters * 0.5;
    return normalizedCoordinates * safeSpanMeters - float2(halfExtentMeters, halfExtentMeters);
}

float2 texelCoordinateToDomainHorizontal(uint2 pixelCoordinate, uint gridDimension, float domainSpanMeters) {
    const float inverseSpanIndex = 1.0 / max(float(gridDimension - 1u), 1.0);
    return gridNormalizedToDomainHorizontal(float2(pixelCoordinate) * inverseSpanIndex, domainSpanMeters);
}

float2 texelCoordinateToWorldHorizontal(uint2 pixelCoordinate, uint gridDimension, float domainSpanMeters,
                                        float2 worldOriginEastSouthMeters) {
    const float2 domainHorizontalMeters =
        texelCoordinateToDomainHorizontal(pixelCoordinate, gridDimension, domainSpanMeters);
    const bool hasWorldOriginOffset = (worldOriginEastSouthMeters.x != 0.0) || (worldOriginEastSouthMeters.y != 0.0);
    return hasWorldOriginOffset ? (worldOriginEastSouthMeters + domainHorizontalMeters) : domainHorizontalMeters;
}

float4 sampleGridTexelNearest(Sampler2D targetTexture, int2 texelCoordinate, uint gridDimension) {
    const int maximumIndex = int(gridDimension - 1u);
    const int2 clampedCoordinate = clamp(texelCoordinate, int2(0, 0), int2(maximumIndex, maximumIndex));
    const float inverseDimension = 1.0 / max(float(gridDimension), 1.0);
    return targetTexture.SampleLevel((float2(clampedCoordinate) + float2(0.5, 0.5)) * inverseDimension, 0.0);
}

float4 sampleGridBilinear(Sampler2D targetTexture, float2 normalizedCoordinates, uint gridDimension) {
    const float maximumTexelFloat = float(gridDimension - 1u);
    const float2 texelCoordinate = saturate(normalizedCoordinates) * maximumTexelFloat;
    const int2 baseTexel = int2(floor(texelCoordinate));
    const float2 fraction = texelCoordinate - float2(baseTexel);

    const float4 sample00 = sampleGridTexelNearest(targetTexture, baseTexel, gridDimension);
    const float4 sample10 = sampleGridTexelNearest(targetTexture, baseTexel + int2(1, 0), gridDimension);
    const float4 sample01 = sampleGridTexelNearest(targetTexture, baseTexel + int2(0, 1), gridDimension);
    const float4 sample11 = sampleGridTexelNearest(targetTexture, baseTexel + int2(1, 1), gridDimension);
    return lerp(lerp(sample00, sample10, fraction.x), lerp(sample01, sample11, fraction.x), fraction.y);
}

void computeCubicBSplineWeights(float2 fraction, out float2 weight0Out, out float2 weight1Out, out float2 weight2Out,
                                out float2 weight3Out) {
    const float2 fractionSquared = fraction * fraction;
    const float2 fractionCubed = fractionSquared * fraction;
    const float2 oneMinus = float2(1.0, 1.0) - fraction;

    weight0Out = (1.0 / 6.0) * oneMinus * oneMinus * oneMinus;
    weight1Out = (1.0 / 6.0) * (3.0 * fractionCubed - 6.0 * fractionSquared + float2(4.0, 4.0));
    weight2Out = (1.0 / 6.0) * (-3.0 * fractionCubed + 3.0 * fractionSquared + 3.0 * fraction + float2(1.0, 1.0));
    weight3Out = (1.0 / 6.0) * fractionCubed;
}

// Exact 16-tap FP32 Cubic B-Spline sampling from any square R32_FLOAT grid (C2-smooth, zero overshoot).
float sampleGridFp32Cubic(Sampler2D targetTexture, float2 normalizedCoordinates, uint gridDimension) {
    const float maximumTexelFloat = float(gridDimension - 1u);
    const float2 texelCoordinate = saturate(normalizedCoordinates) * maximumTexelFloat;
    const int2 baseTexel = int2(floor(texelCoordinate));
    float2 weight0 = float2(0.0, 0.0);
    float2 weight1 = float2(0.0, 0.0);
    float2 weight2 = float2(0.0, 0.0);
    float2 weight3 = float2(0.0, 0.0);
    computeCubicBSplineWeights(texelCoordinate - float2(baseTexel), weight0, weight1, weight2, weight3);
    const float weightsEast[4] = {weight0.x, weight1.x, weight2.x, weight3.x};
    const float weightsSouth[4] = {weight0.y, weight1.y, weight2.y, weight3.y};
    float weightedElevation = 0.0;
    [unroll]
    for (int rowOffset = -1; rowOffset <= 2; ++rowOffset) {
        float rowElevation = 0.0;
        [unroll]
        for (int columnOffset = -1; columnOffset <= 2; ++columnOffset) {
            rowElevation +=
                sampleGridTexelNearest(targetTexture, baseTexel + int2(columnOffset, rowOffset), gridDimension).x *
                weightsEast[columnOffset + 1];
        }
        weightedElevation += rowElevation * weightsSouth[rowOffset + 1];
    }
    return weightedElevation;
}

float sampleCoarseElevationDeltaCubic(Sampler2D evolvedCoarseTexture, Sampler2D baselineCoarseTexture,
                                      float2 normalizedCoordinates) {
    return sampleGridFp32Cubic(evolvedCoarseTexture, normalizedCoordinates, mesoEvolutionCoarseDimension) -
           sampleGridFp32Cubic(baselineCoarseTexture, normalizedCoordinates, mesoEvolutionCoarseDimension);
}

float evaluateSafeMesoNonNegativePower(float nonNegativeBase, float positiveExponent) {
    return nonNegativeBase <= 1.0e-7 ? 0.0 : pow(max(nonNegativeBase, 1.0e-7), positiveExponent);
}

float computeGridEdgeFade(uint2 pixelCoordinate, uint gridDimension, float startFraction, float endFraction) {
    const float halfDimension = float(gridDimension) * 0.5;
    const float edgeDistance = max(abs(float(pixelCoordinate.x) - halfDimension),
                                   abs(float(pixelCoordinate.y) - halfDimension));
    return 1.0 - smoothstep(float(gridDimension) * startFraction, float(gridDimension) * endFraction, edgeDistance);
}

// World-locked texture coordinate into the 128x128 (100 m spacing, +-6,350 m extent) per-cell operator-weight maps.
// Bit-identical across adjacent 10 km tiles' 2,048 m overlap halos (exact 100-texel stride).
float2 computeOperatorWeightsTextureCoordinate(uint2 pixelCoordinate, uint gridDimension, float domainSpanMeters) {
    const float inverseSpanIndex = 1.0 / max(float(gridDimension - 1u), 1.0);
    const float2 tileOffsetMeters =
        (float2(pixelCoordinate) * inverseSpanIndex - float2(0.5, 0.5)) * max(domainSpanMeters, 100.0);
    const float2 seedTexelCoordinate = (tileOffsetMeters + float2(6350.0, 6350.0)) * 0.01;
    return clamp((seedTexelCoordinate + float2(0.5, 0.5)) * (1.0 / 128.0), float2(0.5 / 128.0, 0.5 / 128.0),
                 float2(127.5 / 128.0, 127.5 / 128.0));
}

float resolveEffectivePlanetaryOperatorWeight(float uniformWeight, float perCellWeight, bool usePerCellWeightMaps) {
    return usePerCellWeightMaps ? saturate(perCellWeight) : uniformWeight;
}
