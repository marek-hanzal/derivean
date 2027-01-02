// Shared GPU schemas, packed 3-ring clipmap coordinate helpers, and 100% data-driven uniform continuum rheology &
// dispersion laws for the Unified Multi-Scale GPU Fluid Pipeline (#789), Shoreline Wavelets (#724), and Analytic
// Refractive Caustics & Underwater God-Rays (#730). Zero hardcoded material branches.
// References: Macklin & Muller (2013); Hu et al. (2018); Truong & Yuksel (2018); Jeschke & Wojtan (2018, 2020);
// Papanastasiou (1987); O'Brien & Hodgins (1995); Mei, Decaudin & Hu (2007); Shah, Konttinen & Pattanaik (2007);
// Daimon & Masumura (2007) (docs/credits.md).
#pragma once

static const uint unifiedFluidShallowWaterRingCount = 3u;
static const uint unifiedFluidShallowWaterRingCellsPerSide = 256u;
static const uint unifiedFluidShallowWaterAtlasWidthCells = 768u;
static const uint unifiedFluidShallowWaterAtlasHeightCells = 256u;

static const float unifiedFluidMassExchangeFixedPointScale = 10000.0;
static const float unifiedFluidGridMassFixedPointScale = 1000.0;
static const float unifiedFluidGridMomentumFixedPointScale = 1000.0;

static const uint unifiedFluidParticleCapacity = 131072u;
static const uint unifiedFluidGridDimensionEast = 64u;
static const uint unifiedFluidGridDimensionUp = 32u;
static const uint unifiedFluidGridDimensionSouth = 64u;
static const uint unifiedFluidGridTotalNodeCount = 131072u;

static const uint unifiedFluidWaveletSpectrumCellsPerSide = 128u;
static const uint unifiedFluidWaveletFieldCellsPerSide = 256u;
static const uint unifiedFluidWaveletDirectionBinCount = 8u;

static const uint unifiedFluidFlagShallowWaterActive = 1u << 0u;
static const uint unifiedFluidFlagShorelineWaveletsActive = 1u << 1u;
static const uint unifiedFluidFlagThreeDimensionalParticlesActive = 1u << 2u;
static const uint unifiedFluidFlagRefractiveCausticsActive = 1u << 3u;
static const uint unifiedFluidFlagUnderwaterGodRaysActive = 1u << 4u;

static const float unifiedFluidDepthLimitedBreakingRatio = 0.78;
static const float unifiedFluidPapanastasiouExponentSeconds = 25.0;
static const float unifiedFluidPi = 3.14159265359;
static const float unifiedFluidTwoPi = 6.28318530718;

// Matches C++ FluidParticleImpulseInjection (64 bytes = 4 x float4, std140).
struct FluidParticleImpulseInjection {
    float4 centerChartAndRadiusMeters;
    float4 velocityAndVolumeRate;
    float4 thermalAndRheologyParameters;
    float4 opticalAndEmissionBudget;
};

// Matches C++ UnifiedFluidSamplingUniforms (128 bytes = 8 x float4, std140).
struct UnifiedFluidSamplingUniforms {
    float4 shallowWaterRingOriginsAndSpacing[3];
    float4 shorelineWaveletOriginSpanAndActive;
    float4 fluidTimeCycleRefractiveAndDispersion;
    float4 underwaterCameraState;
    float4 underwaterAbsorptionAndBackscatter;
    uint4 featureFlagsAndParticleCounters;
};

static const uint unifiedFluidControlBitSparseSdfBandAActive = 1u << 0u;
static const uint unifiedFluidControlBitColdParticleReset = 1u << 1u;
static const uint unifiedFluidControlBitClearParticleGridAndCounters = 1u << 2u;
static const uint unifiedFluidControlBitClearMassExchangeBuffer = 1u << 3u;

// Matches C++ UnifiedFluidSimulationUniforms (528 bytes = 33 x float4, std140).
struct UnifiedFluidSimulationUniforms {
    float4 currentRingOriginsSpacingAndReset[3];
    float4 previousRingOriginsSpacingAndValid[3];
    float4 timingGravityAndAmbientTemperature;
    float4 particleGridOriginAndSpacingMeters;
    float4 observerChartAndActiveRadiusMeters;
    float4 waveletOriginSpanAndReset;
    float4 offshoreWaveDirectionHeightAndFrequency;
    float4 defaultMaterialRheologyParameters;
    float4 materialOverrideThermalParameters;
    float4 materialOverrideArrheniusParameters;
    float4 meltMaterialRheologyParameters;
    float4 meltMaterialThermalAndArrheniusParameters;
    uint4 simulationFlagsAndCounts;
    FluidParticleImpulseInjection impulseInjections[4];
};

// Matches C++ GpuFluidParticle (64 bytes = 4 x float4, std140).
struct GpuFluidParticle {
    float4 positionChartAndMassKilograms;
    float4 velocityChartAndRadiusMeters;
    float4 thermalAndRheologyState;
    float4 dynamicsTurbidityAgeAndOpacity;
};

// Matches C++ GpuFluidParticleGridNode (16 bytes, std140).
struct GpuFluidParticleGridNode {
    int massFixedPoint;
    int momentumEastFixedPoint;
    int momentumUpFixedPoint;
    int momentumSouthFixedPoint;
};

// Matches C++ UnifiedFluidNarrowRangeUniforms (80 bytes = 5 x float4, std140).
struct UnifiedFluidNarrowRangeUniforms {
    float4 viewportOriginAndInverseTargetSize;
    float4 projectionNearFarAndFlags;
    float4 filterKernelParameters;
    float4 filterDirectionAndTangentHalfFieldOfView;
    uint4 targetAndViewportDimensions;
};

// Matches C++ UnifiedFluidSubmergedOpticsUniforms (96 bytes = 6 x float4, std140).
struct UnifiedFluidSubmergedOpticsUniforms {
    float4 viewportOriginAndInverseTargetSize;
    float4 projectionNearFarAndFlags;
    float4 causticOpticsParameters;
    float4 underwaterMediumParameters;
    float4 underwaterAbsorptionAndBackscatter;
    uint4 targetAndViewportDimensions;
};

// Maps a chart position inside a packed 3-ring 768x256 shallow-water atlas to clamped UV coordinates and validity weight.
float2 resolveShallowWaterRingAtlasTextureCoordinate(float4 ringOriginSpacingAndActive, uint ringIndex,
                                                     float2 chartPositionMeters, out float interiorBlendWeightOut) {
    const float cellSpacingMeters = max(ringOriginSpacingAndActive.z, 0.25);
    const float ringSpanMeters = cellSpacingMeters * float(unifiedFluidShallowWaterRingCellsPerSide);
    const float2 localNormalized = (chartPositionMeters - ringOriginSpacingAndActive.xy) / ringSpanMeters;
    const float borderClearance =
        min(min(localNormalized.x, 1.0 - localNormalized.x), min(localNormalized.y, 1.0 - localNormalized.y));
    interiorBlendWeightOut = smoothstep(0.02, 0.14, borderClearance) * saturate(ringOriginSpacingAndActive.w);
    const float halfTexelRing = 0.5 / float(unifiedFluidShallowWaterRingCellsPerSide);
    const float2 clampedLocal =
        clamp(localNormalized, float2(halfTexelRing, halfTexelRing), float2(1.0 - halfTexelRing, 1.0 - halfTexelRing));
    const float atlasHorizontalCoordinate =
        (float(ringIndex) + clampedLocal.x) * (1.0 / float(unifiedFluidShallowWaterRingCount));
    return float2(atlasHorizontalCoordinate, clampedLocal.y);
}

// Samples the finest valid shallow-water clipmap ring at chartPositionMeters with smooth cross-ring transition.
float4 sampleShallowWaterClipmapAtlas(Sampler2D atlasTexture, UnifiedFluidSamplingUniforms samplingUniforms,
                                      float2 chartPositionMeters, out float coverageWeightOut) {
    coverageWeightOut = 0.0;
    [unroll]
    for (uint ringIndex = 0u; ringIndex < unifiedFluidShallowWaterRingCount; ++ringIndex) {
        float interiorWeight = 0.0;
        const float2 atlasCoordinate = resolveShallowWaterRingAtlasTextureCoordinate(
            samplingUniforms.shallowWaterRingOriginsAndSpacing[ringIndex], ringIndex, chartPositionMeters,
            interiorWeight);
        if (interiorWeight > 1.0e-4) {
            float4 fineSample = atlasTexture.SampleLevel(atlasCoordinate, 0.0);
            if (interiorWeight < 0.999 && (ringIndex + 1u) < unifiedFluidShallowWaterRingCount) {
                float coarseWeight = 0.0;
                const float2 coarseCoordinate = resolveShallowWaterRingAtlasTextureCoordinate(
                    samplingUniforms.shallowWaterRingOriginsAndSpacing[ringIndex + 1u], ringIndex + 1u,
                    chartPositionMeters, coarseWeight);
                if (coarseWeight > 1.0e-4) {
                    const float4 coarseSample = atlasTexture.SampleLevel(coarseCoordinate, 0.0);
                    fineSample = lerp(coarseSample, fineSample, interiorWeight);
                    coverageWeightOut = max(interiorWeight, coarseWeight);
                    return fineSample;
                }
            }
            coverageWeightOut = interiorWeight;
            return fineSample;
        }
    }
    return float4(0.0, 0.0, 0.0, 0.0);
}

// Uniform Arrhenius temperature-dependent viscosity [Pa*s] evaluated cleanly from numeric parameters (zero branches).
float evaluateUniformArrheniusViscosity(float referenceViscosityPascalSeconds, float temperatureKelvin,
                                        float referenceTemperatureKelvin, float activationTemperatureKelvin,
                                        float solidusTemperatureKelvin, float liquidusTemperatureKelvin) {
    const float safeTemperature = max(temperatureKelvin, 50.0);
    const float safeReference = max(referenceTemperatureKelvin, 50.0);
    const float exponent =
        clamp(activationTemperatureKelvin * ((1.0 / safeTemperature) - (1.0 / safeReference)), -10.0, 12.0);
    float viscosity = max(referenceViscosityPascalSeconds, 1.0e-6) * exp(exponent);
    const float phaseSpan = liquidusTemperatureKelvin - solidusTemperatureKelvin;
    if (phaseSpan > 1.0e-3 && safeTemperature < liquidusTemperatureKelvin) {
        const float solidifiedFraction = saturate((liquidusTemperatureKelvin - safeTemperature) / phaseSpan);
        viscosity *= exp(10.0 * solidifiedFraction * solidifiedFraction);
    }
    return clamp(viscosity, 1.0e-6, 1.0e7);
}

// Uniform Bingham-Papanastasiou (1987) effective dynamic viscosity [Pa*s] and shallow-water yield mobilization factor.
float evaluateUniformBinghamEffectiveViscosity(float baseDynamicViscosityPascalSeconds, float yieldStrengthPascals,
                                               float strainRatePerSecond) {
    if (yieldStrengthPascals <= 1.0e-6) {
        return clamp(baseDynamicViscosityPascalSeconds, 1.0e-6, 1.0e7);
    }
    const float safeStrainRate = max(abs(strainRatePerSecond), 1.0e-4);
    const float regularization = 1.0 - exp(-unifiedFluidPapanastasiouExponentSeconds * safeStrainRate);
    return clamp(baseDynamicViscosityPascalSeconds + (yieldStrengthPascals / safeStrainRate) * regularization,
                 1.0e-6, 1.0e7);
}

float evaluateUniformBinghamMobilizationFactor(float basalShearStressPascals, float yieldStrengthPascals) {
    if (yieldStrengthPascals <= 1.0e-6) {
        return 1.0;
    }
    return saturate((basalShearStressPascals - yieldStrengthPascals) / max(basalShearStressPascals, 1.0e-5));
}

// Capillary-gravity dispersion omega(k, h), phase speed c_p, and group speed c_g (Jeschke & Wojtan 2018).
void evaluateCapillaryGravityDispersion(float wavenumberRadiansPerMeter, float fluidDepthMeters,
                                        float gravityMetersPerSecondSquared, float surfaceTensionNewtonsPerMeter,
                                        float densityKilogramsPerCubicMeter, out float angularFrequencyOut,
                                        out float phaseSpeedOut, out float groupSpeedOut) {
    const float safeWavenumber = max(wavenumberRadiansPerMeter, 1.0e-4);
    const float safeDepth = max(fluidDepthMeters, 0.02);
    const float capillaryTerm = max(surfaceTensionNewtonsPerMeter, 0.0) / max(densityKilogramsPerCubicMeter, 1.0);
    const float wavenumberDepthProduct = min(safeWavenumber * safeDepth, 16.0);
    const float hyperbolicTangentProduct = tanh(wavenumberDepthProduct);
    const float hyperbolicCosineProduct = cosh(wavenumberDepthProduct);
    const float hyperbolicSecantSquared = 1.0 / max(hyperbolicCosineProduct * hyperbolicCosineProduct, 1.0);
    const float baseTerm =
        max(gravityMetersPerSecondSquared, 0.1) * safeWavenumber +
        capillaryTerm * safeWavenumber * safeWavenumber * safeWavenumber;
    const float derivativeTerm =
        max(gravityMetersPerSecondSquared, 0.1) + 3.0 * capillaryTerm * safeWavenumber * safeWavenumber;
    angularFrequencyOut = sqrt(max(baseTerm * hyperbolicTangentProduct, 1.0e-8));
    phaseSpeedOut = angularFrequencyOut / safeWavenumber;
    groupSpeedOut =
        0.5 * (derivativeTerm * hyperbolicTangentProduct + baseTerm * safeDepth * hyperbolicSecantSquared) /
        max(angularFrequencyOut, 1.0e-5);
}

// Packs a 3D Eulerian grid coordinate into a flat buffer index inside 64x32x64.
uint computeParticleGridLinearIndex(uint3 gridCoordinate) {
    return (gridCoordinate.z * unifiedFluidGridDimensionUp + gridCoordinate.y) * unifiedFluidGridDimensionEast +
           gridCoordinate.x;
}

// Deterministic hash for particle jitter without temporal flicker.
float evaluateUnifiedFluidHash(uint seedValue) {
    uint state = seedValue * 747796405u + 2891336453u;
    uint word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    word = (word >> 22u) ^ word;
    return float(word) * (1.0 / 4294967295.0);
}
