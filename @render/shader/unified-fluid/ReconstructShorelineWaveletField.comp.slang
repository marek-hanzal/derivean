// #724 Shoreline Water Surface Wavelets Pass 2 (Jeschke & Wojtan SIGGRAPH 2018 / SCA 2020):
// Synthesizes phase-coherent 256x256 coastal wave elevation, analytical spatial slopes (dEta/dx, dEta/dz), and
// physical depth-limited shoaling surf-breaking intensity from the 8-direction wavelet amplitude spectrum.
// Strictly 0.0 on flat zero-gradient uniform beds and in sheltered zero-exposure water (zero static coastal cheats).
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Sampler2D waveletBins03Texture : register(t0, space0) : register(s0, space0);
Sampler2D waveletBins47Texture : register(t1, space0) : register(s1, space0);
Sampler2D waveletBathymetryTexture : register(t2, space0) : register(s2, space0);
WTexture2D<float4> waveletResolvedFieldOut : register(u0, space1);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b0, space2);
#else
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
Sampler2D waveletBins03Texture;
Sampler2D waveletBins47Texture;
Sampler2D waveletBathymetryTexture;
WTexture2D<float4> waveletResolvedFieldOut;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= unifiedFluidWaveletFieldCellsPerSide ||
        threadIdentifier.y >= unifiedFluidWaveletFieldCellsPerSide) {
        return;
    }

    const uint2 texelCoordinate = uint2(threadIdentifier.x, threadIdentifier.y);
    const float2 normalizedCoordinate =
        (float2(threadIdentifier.xy) + float2(0.5, 0.5)) / float(unifiedFluidWaveletFieldCellsPerSide);
    const float4 bathymetrySample = waveletBathymetryTexture.SampleLevel(normalizedCoordinate, 0.0);
    const float fluidDepthMeters = max(bathymetrySample.x, 0.0);
    const float shorelineSlopeOrObstacleGate = saturate(bathymetrySample.w);

    if (fluidDepthMeters <= 0.015 || shorelineSlopeOrObstacleGate <= 1.0e-4) {
        waveletResolvedFieldOut.Store(texelCoordinate, float4(0.0, 0.0, 0.0, 0.0));
        return;
    }

    const float4 bins03 = waveletBins03Texture.SampleLevel(normalizedCoordinate, 0.0);
    const float4 bins47 = waveletBins47Texture.SampleLevel(normalizedCoordinate, 0.0);
    const float amplitudes[8] = {bins03.x, bins03.y, bins03.z, bins03.w, bins47.x, bins47.y, bins47.z, bins47.w};

    const float domainSpanMeters = max(simulationUniforms.waveletOriginSpanAndReset.z, 64.0);
    const float2 chartPositionMeters =
        simulationUniforms.waveletOriginSpanAndReset.xy + normalizedCoordinate * domainSpanMeters;
    const float elapsedSeconds = simulationUniforms.timingGravityAndAmbientTemperature.y;
    const float gravity = max(simulationUniforms.timingGravityAndAmbientTemperature.z, 0.1);
    const float offshoreOmega = max(simulationUniforms.offshoreWaveDirectionHeightAndFrequency.w, 0.35);
    const float deepWavenumber = (offshoreOmega * offshoreOmega) / gravity;
    // Wavelength compression as waves shoal into shallow coastal water (solving omega = sqrt(g*k*tanh(k*h))).
    const float primaryWavenumber =
        clamp(deepWavenumber / max(sqrt(tanh(max(deepWavenumber * fluidDepthMeters, 0.015))), 0.18), 0.08, 1.35);
    const float harmonicWavenumber = primaryWavenumber * 1.95;

    float totalElevationMeters = 0.0;
    float2 totalSlope = float2(0.0, 0.0);
    float totalAmplitudeSum = 0.0;

    [unroll]
    for (uint binIndex = 0u; binIndex < unifiedFluidWaveletDirectionBinCount; ++binIndex) {
        const float amplitude = amplitudes[binIndex];
        if (amplitude <= 1.0e-4) {
            continue;
        }
        const float angleRadians = float(binIndex) * (unifiedFluidTwoPi / float(unifiedFluidWaveletDirectionBinCount));
        const float2 waveDirectionUnit = float2(cos(angleRadians), sin(angleRadians));
        // Deterministic per-direction phase salt prevents artificial radial rosette interference at chart origin.
        const float phaseSalt = float(binIndex) * 1.317;
        const float phasePrimary =
            primaryWavenumber * dot(chartPositionMeters, waveDirectionUnit) - offshoreOmega * elapsedSeconds + phaseSalt;
        const float phaseHarmonic =
            harmonicWavenumber * dot(chartPositionMeters, waveDirectionUnit) - (offshoreOmega * 1.42) * elapsedSeconds +
            phaseSalt * 2.1;

        // Asymmetric Stokes-skewed coastal wave profile (sharper crests, flatter troughs in shallow water).
        const float shallowSkewness = (1.0 - smoothstep(1.0, 12.0, fluidDepthMeters)) * 0.28;
        const float sinPrimary = sin(phasePrimary);
        const float cosPrimary = cos(phasePrimary);
        const float cosTwoPrimary = cos(2.0 * phasePrimary);
        const float sinTwoPrimary = sin(2.0 * phasePrimary);
        const float sinHarmonic = sin(phaseHarmonic);
        const float cosHarmonic = cos(phaseHarmonic);

        const float waveDisplacement =
            amplitude * (cosPrimary + shallowSkewness * cosTwoPrimary + 0.18 * cosHarmonic);
        const float waveDerivative =
            amplitude * (-primaryWavenumber * (sinPrimary + 2.0 * shallowSkewness * sinTwoPrimary) -
                         0.18 * harmonicWavenumber * sinHarmonic);

        totalElevationMeters += waveDisplacement;
        totalSlope += waveDirectionUnit * waveDerivative;
        totalAmplitudeSum += amplitude;
    }

    // Smooth coastal envelope: wavelets dominate shallow nearshore (0.05..14 m) and fade smoothly into deep JONSWAP.
    const float coastalDepthEnvelope =
        smoothstep(0.02, 0.24, fluidDepthMeters) * (1.0 - smoothstep(6.0, 18.0, fluidDepthMeters)) *
        shorelineSlopeOrObstacleGate;
    const float maximumCrestMeters = min(0.55 * fluidDepthMeters, 1.85);
    const float resolvedElevationMeters =
        clamp(totalElevationMeters * coastalDepthEnvelope, -0.42 * fluidDepthMeters, maximumCrestMeters);
    const float2 resolvedSlope = clamp(totalSlope * coastalDepthEnvelope, float2(-0.65, -0.65), float2(0.65, 0.65));

    // Physical McCowan depth-limited surf breaking strictly on sloping shallow shoals (H_local / h > 0.78, h < 2.2 m).
    const float localWaveHeightMeters = 2.0 * totalAmplitudeSum;
    const float breakingRatio = localWaveHeightMeters / max(fluidDepthMeters, 0.12);
    const float shoalDepthGate = (1.0 - smoothstep(0.9, 2.4, fluidDepthMeters)) * smoothstep(0.03, 0.18, fluidDepthMeters);
    const float crestPhaseGate = smoothstep(-0.1, 0.55, totalElevationMeters / max(totalAmplitudeSum, 0.05));
    const float surfBreakingIntensity =
        saturate(smoothstep(unifiedFluidDepthLimitedBreakingRatio, 1.25, breakingRatio) * shoalDepthGate *
                 shorelineSlopeOrObstacleGate * (0.35 + 0.65 * crestPhaseGate));

    waveletResolvedFieldOut.Store(
        texelCoordinate, float4(resolvedElevationMeters, resolvedSlope.x, resolvedSlope.y, surfBreakingIntensity));
}
