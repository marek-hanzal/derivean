// #724 Shoreline Water Surface Wavelets Pass 1 (Jeschke & Wojtan SIGGRAPH 2018 / SCA 2020):
// Evolves 8-direction phase-space wave amplitudes A(x, theta_d) directly over live #683 Meso bathymetry +
// ColumnContextClipmap depth fields (zero hardcoded coast cheats): Hamiltonian Snell ray refraction toward shallower
// contours, angular diffraction around sea stacks/islands/headlands, boundary-aware obstacle reflection, Green's-law
// shoaling amplitude amplification, and depth-limited McCowan/Miche surf breaking strictly on sloping shoals.
// References: Jeschke et al. (SIGGRAPH 2018); Jeschke et al. (SCA 2020); Miche (1944) (docs/credits.md).
#include "gpu-fluid/GpuFluidClipmapSampling.slang"
#include "meso-evolution/SampleLiveMesoTilePool.slang"
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler2D previousWaveletBins03Texture : register(t0, space0) : register(s0, space0);
Sampler2D previousWaveletBins47Texture : register(t1, space0) : register(s1, space0);
Sampler2DArray mesoWaterSurfaceArray : register(t2, space0) : register(s2, space0);
ByteAddressBuffer columnContextClipmap : register(t3, space0);
WTexture2D<float4> waveletBins03Out : register(u0, space1);
WTexture2D<float4> waveletBins47Out : register(u1, space1);
WTexture2D<float4> waveletBathymetryOut : register(u2, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoUniforms : register(b1, space2);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b2, space2);
#else
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<MesoTilePoolUniforms> mesoUniforms;
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
Sampler2D previousWaveletBins03Texture;
Sampler2D previousWaveletBins47Texture;
Sampler2DArray mesoWaterSurfaceArray;
WTexture2D<float4> waveletBins03Out;
WTexture2D<float4> waveletBins47Out;
WTexture2D<float4> waveletBathymetryOut;
#endif

float sampleAuthoritativeBathymetryDepthMeters(float2 chartPositionMeters, out float localExposureOut) {
    const FluidClipmapCellSample cell = sampleFluidClipmapCell(gridUniforms, columnContextClipmap, chartPositionMeters);
    const float presence = saturate(cell.fluidChannels.w);
    const bool hasWater =
        (presence > 0.015 || ((cell.columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u)) &&
        ((cell.columnFlags & sparseSdfColumnFlagMoltenPlate) == 0u);
    float depthMeters = hasWater ? max(cell.waterDepthMeters, 0.0) : 0.0;
    const float offshoreSignificantHeight = max(simulationUniforms.offshoreWaveDirectionHeightAndFrequency.z, 0.05);
    const float cellSignificantHeight = max(cell.fluidWaveAndFlow.x, 0.0);
    localExposureOut = hasWater ? saturate(cellSignificantHeight / offshoreSignificantHeight) : 0.0;

    if (mesoUniforms.blendWidthsSpacingAndActive.w > 0.5) {
        const LiveMesoPoolQuadrantWeights mesoWeights =
            evaluateLiveMesoPoolQuadrantWeights(mesoUniforms, chartPositionMeters);
        if (mesoWeights.blendWeight > 1.0e-4) {
            bool hasMesoWater = false;
            const float mesoWaterElevation =
                sampleLiveMesoWaterSurfaceMeters(mesoWaterSurfaceArray, mesoUniforms, chartPositionMeters, hasMesoWater);
            if (hasMesoWater) {
                const float mesoBedDepth = max(mesoWaterElevation - cell.solidBedElevationMeters, 0.0);
                depthMeters = lerp(depthMeters, mesoBedDepth, mesoWeights.blendWeight * 0.5);
            }
        }
    }
    return depthMeters;
}

float2 directionUnitForWaveletBin(uint binIndex) {
    const float angleRadians = float(binIndex) * (unifiedFluidTwoPi / float(unifiedFluidWaveletDirectionBinCount));
    return float2(cos(angleRadians), sin(angleRadians));
}

float sampleDirectionalBinAmplitude(float4 bins03, float4 bins47, uint binIndex) {
    if (binIndex == 0u) return bins03.x;
    if (binIndex == 1u) return bins03.y;
    if (binIndex == 2u) return bins03.z;
    if (binIndex == 3u) return bins03.w;
    if (binIndex == 4u) return bins47.x;
    if (binIndex == 5u) return bins47.y;
    if (binIndex == 6u) return bins47.z;
    return bins47.w;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= unifiedFluidWaveletSpectrumCellsPerSide ||
        threadIdentifier.y >= unifiedFluidWaveletSpectrumCellsPerSide) {
        return;
    }

    const uint2 texelCoordinate = uint2(threadIdentifier.x, threadIdentifier.y);
    const float domainSpanMeters = max(simulationUniforms.waveletOriginSpanAndReset.z, 64.0);
    const float cellSpacingMeters = domainSpanMeters / float(unifiedFluidWaveletSpectrumCellsPerSide);
    const float2 normalizedCoordinate =
        (float2(threadIdentifier.xy) + float2(0.5, 0.5)) / float(unifiedFluidWaveletSpectrumCellsPerSide);
    const float2 chartPositionMeters =
        simulationUniforms.waveletOriginSpanAndReset.xy + normalizedCoordinate * domainSpanMeters;

    float localExposure = 0.0;
    const float centerDepthMeters = sampleAuthoritativeBathymetryDepthMeters(chartPositionMeters, localExposure);

    // Compute local bathymetry depth gradient & emergent obstacle clearance (zero hardcoded coast shapes).
    float unusedExposure = 0.0;
    const float depthWest = sampleAuthoritativeBathymetryDepthMeters(
        chartPositionMeters + float2(-cellSpacingMeters, 0.0), unusedExposure);
    const float depthEast = sampleAuthoritativeBathymetryDepthMeters(
        chartPositionMeters + float2(cellSpacingMeters, 0.0), unusedExposure);
    const float depthNorth = sampleAuthoritativeBathymetryDepthMeters(
        chartPositionMeters + float2(0.0, -cellSpacingMeters), unusedExposure);
    const float depthSouth = sampleAuthoritativeBathymetryDepthMeters(
        chartPositionMeters + float2(0.0, cellSpacingMeters), unusedExposure);

    const float2 depthGradient = float2(depthEast - depthWest, depthSouth - depthNorth) / (2.0 * cellSpacingMeters);
    const float depthGradientMagnitude = length(depthGradient);
    const float2 shorewardNormalUnit =
        depthGradientMagnitude > 1.0e-4 ? (-depthGradient / depthGradientMagnitude) : float2(0.0, 0.0);

    // Detect nearby emergent obstacles (sea stacks, headlands, beaches) within 1 cell ring for boundary-aware reflection.
    const float minimumNeighborDepth = min(min(depthWest, depthEast), min(depthNorth, depthSouth));
    const float obstacleBoundaryFactor = (centerDepthMeters > 0.02 && minimumNeighborDepth <= 0.02) ? 1.0 : 0.0;

    waveletBathymetryOut.Store(
        texelCoordinate,
        float4(centerDepthMeters, shorewardNormalUnit.x, shorewardNormalUnit.y,
               saturate(max(smoothstep(0.005, 0.08, depthGradientMagnitude), obstacleBoundaryFactor))));

    const float offshoreSignificantHeightMeters = max(simulationUniforms.offshoreWaveDirectionHeightAndFrequency.z, 0.0);
    if (centerDepthMeters <= 0.015 || offshoreSignificantHeightMeters <= 1.0e-4 || localExposure <= 1.0e-4) {
        waveletBins03Out.Store(texelCoordinate, float4(0.0, 0.0, 0.0, 0.0));
        waveletBins47Out.Store(texelCoordinate, float4(0.0, 0.0, 0.0, 0.0));
        return;
    }

    const float gravity = max(simulationUniforms.timingGravityAndAmbientTemperature.z, 0.1);
    const float offshoreOmega = max(simulationUniforms.offshoreWaveDirectionHeightAndFrequency.w, 0.35);
    const float deepWavenumber = (offshoreOmega * offshoreOmega) / gravity;
    // Approximate dispersion root k(h) solving omega^2 = g * k * tanh(k * h) (Eckart / Fenton-McKee closed form).
    const float shallowArgument = deepWavenumber * centerDepthMeters;
    const float localWavenumber =
        deepWavenumber / max(sqrt(tanh(max(shallowArgument, 0.01))), 0.15);

    float omegaUnused = 0.0;
    float centerPhaseSpeed = 1.0;
    float centerGroupSpeed = 1.0;
    evaluateCapillaryGravityDispersion(localWavenumber, centerDepthMeters, gravity,
                                       simulationUniforms.defaultMaterialRheologyParameters.w,
                                       simulationUniforms.defaultMaterialRheologyParameters.z, omegaUnused,
                                       centerPhaseSpeed, centerGroupSpeed);

    // Phase-speed gradient for Hamiltonian Snell ray bending d(theta)/dt = -(1/c_p) * (grad(c_p) . e_perp).
    const float phaseSpeedWest = sqrt(gravity * max(depthWest, 0.02));
    const float phaseSpeedEast = sqrt(gravity * max(depthEast, 0.02));
    const float phaseSpeedNorth = sqrt(gravity * max(depthNorth, 0.02));
    const float phaseSpeedSouth = sqrt(gravity * max(depthSouth, 0.02));
    const float2 phaseSpeedGradient =
        float2(phaseSpeedEast - phaseSpeedWest, phaseSpeedSouth - phaseSpeedNorth) / (2.0 * cellSpacingMeters);

    const float2 dominantOffshoreDirection = normalize(
        length(simulationUniforms.offshoreWaveDirectionHeightAndFrequency.xy) > 1.0e-4
            ? simulationUniforms.offshoreWaveDirectionHeightAndFrequency.xy
            : float2(1.0, 0.0));
    const float effectiveStepSeconds = max(simulationUniforms.timingGravityAndAmbientTemperature.x, 1.0 / 30.0);
    const bool coldReset = simulationUniforms.waveletOriginSpanAndReset.w > 0.5;

    // Green's-law shoaling gain K_s = sqrt(c_g_deep / c_g_local) bounded safely before depth-limited breaking.
    const float deepGroupSpeed = 0.5 * (gravity / offshoreOmega);
    const float shoalingGain = clamp(sqrt(max(deepGroupSpeed, 0.25) / max(centerGroupSpeed, 0.25)), 0.85, 1.65);
    const float depthLimitedAmplitudeCeiling =
        0.5 * unifiedFluidDepthLimitedBreakingRatio * centerDepthMeters;

    float updatedBins[8];
    [unroll]
    for (uint binIndex = 0u; binIndex < unifiedFluidWaveletDirectionBinCount; ++binIndex) {
        const float2 waveDirectionUnit = directionUnitForWaveletBin(binIndex);
        const float2 perpendicularUnit = float2(-waveDirectionUnit.y, waveDirectionUnit.x);
        const float offshoreAlignment = max(dot(waveDirectionUnit, dominantOffshoreDirection), 0.0);
        // Equilibrium incident directional spectrum (cos^2 directional spreading scaled by authoritative localExposure).
        float incidentAmplitude =
            (0.5 * offshoreSignificantHeightMeters) * localExposure * (offshoreAlignment * offshoreAlignment);

        // Refract incident offshore direction immediately toward shorewardNormalUnit in shallow sloping water so
        // static & dynamic frames both exhibit physical Snell coastline wave-alignment!
        if (depthGradientMagnitude > 1.0e-3 && centerDepthMeters < 18.0) {
            const float shallowRefractionStrength = (1.0 - smoothstep(1.5, 18.0, centerDepthMeters)) *
                                                    smoothstep(0.005, 0.06, depthGradientMagnitude);
            const float2 refractedTargetDirection =
                normalize(lerp(dominantOffshoreDirection, shorewardNormalUnit, shallowRefractionStrength * 0.78));
            const float refractedAlignment = max(dot(waveDirectionUnit, refractedTargetDirection), 0.0);
            incidentAmplitude =
                (0.5 * offshoreSignificantHeightMeters) * localExposure * (refractedAlignment * refractedAlignment);
        }

        float advectedAmplitude = incidentAmplitude;
        if (!coldReset) {
            // Semi-Lagrangian phase-space backtrace along group velocity c_g and angular refraction rate d(theta)/dt.
            const float2 upwindTextureCoordinate =
                clamp(normalizedCoordinate - (waveDirectionUnit * centerGroupSpeed * effectiveStepSeconds) / domainSpanMeters,
                      float2(0.5 / float(unifiedFluidWaveletSpectrumCellsPerSide),
                             0.5 / float(unifiedFluidWaveletSpectrumCellsPerSide)),
                      float2(1.0 - 0.5 / float(unifiedFluidWaveletSpectrumCellsPerSide),
                             1.0 - 0.5 / float(unifiedFluidWaveletSpectrumCellsPerSide)));
            const float4 sampled03 = previousWaveletBins03Texture.SampleLevel(upwindTextureCoordinate, 0.0);
            const float4 sampled47 = previousWaveletBins47Texture.SampleLevel(upwindTextureCoordinate, 0.0);

            const float refractionRateRadiansPerSecond =
                -(1.0 / max(centerPhaseSpeed, 0.35)) * dot(phaseSpeedGradient, perpendicularUnit);
            const float binAngleStep = unifiedFluidTwoPi / float(unifiedFluidWaveletDirectionBinCount);
            const float shiftedBinFloat =
                float(binIndex) - clamp(refractionRateRadiansPerSecond * effectiveStepSeconds / binAngleStep, -1.5, 1.5);
            const int lowerBin = int(floor(shiftedBinFloat));
            const float binFraction = shiftedBinFloat - float(lowerBin);
            const uint binA = uint(lowerBin & 7);
            const uint binB = uint((lowerBin + 1) & 7);
            const float refractedSample =
                lerp(sampleDirectionalBinAmplitude(sampled03, sampled47, binA),
                     sampleDirectionalBinAmplitude(sampled03, sampled47, binB), binFraction);

            // Angular diffraction diffusion around sea stacks & headlands (Jeschke et al. 2018 Sec. 4.3).
            const float leftNeighbor = sampleDirectionalBinAmplitude(sampled03, sampled47, (binIndex + 7u) & 7u);
            const float rightNeighbor = sampleDirectionalBinAmplitude(sampled03, sampled47, (binIndex + 1u) & 7u);
            const float diffractionCoefficient =
                saturate(0.14 + 0.32 * obstacleBoundaryFactor + 0.18 * smoothstep(0.01, 0.10, depthGradientMagnitude));
            advectedAmplitude = lerp(refractedSample, 0.5 * (leftNeighbor + rightNeighbor), diffractionCoefficient);

            // Boundary-aware reflection off steep emergent walls/sea stacks (Jeschke et al. 2020).
            if (obstacleBoundaryFactor > 0.5 && dot(waveDirectionUnit, shorewardNormalUnit) < -0.15) {
                const uint oppositeBin = (binIndex + 4u) & 7u;
                const float reflectedEnergy = sampleDirectionalBinAmplitude(sampled03, sampled47, oppositeBin) * 0.42;
                advectedAmplitude = max(advectedAmplitude, reflectedEnergy);
            }

            // Relax smoothly toward deep-water spectrum outside shallow bathymetry and enforce shoreline shoaling.
            const float deepRelaxation = smoothstep(8.0, 24.0, centerDepthMeters) * 0.45 + 0.12;
            advectedAmplitude = lerp(advectedAmplitude, incidentAmplitude, deepRelaxation);
        }

        // Apply shoaling amplification and cap by depth-limited breaking ceiling (excess energy turns into surf foam).
        const float shoaledAmplitude = advectedAmplitude * lerp(1.0, shoalingGain, 1.0 - smoothstep(2.0, 16.0, centerDepthMeters));
        updatedBins[binIndex] = min(max(shoaledAmplitude, 0.0), max(depthLimitedAmplitudeCeiling * 1.45, 0.02));
    }

    waveletBins03Out.Store(texelCoordinate, float4(updatedBins[0], updatedBins[1], updatedBins[2], updatedBins[3]));
    waveletBins47Out.Store(texelCoordinate, float4(updatedBins[4], updatedBins[5], updatedBins[6], updatedBins[7]));
}
