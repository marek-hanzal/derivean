// Layer A Pass 3: Conservative depth/velocity/temperature integration across all 3 clipmap rings, exact atomic
// 2D <-> 3D mass-exchange application on Ring 0, discrete vorticity & aerated breaking foam update, and Lagrangian
// velocity-advected flow patch phase transport (eliminating rubbery UV warping).
// References: O'Brien & Hodgins (1995); Mei, Decaudin & Hu (2007); Vlachos (2010); Papanastasiou (1987)
// (docs/credits.md).
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Texture2D<float4> shallowWaterStateIn : register(t0, space0);
Texture2D<float4> shallowWaterBedAndTurbidityTexture : register(t1, space0);
Texture2D<float4> shallowWaterFluxTexture : register(t2, space0);
Texture2D<float4> shallowWaterFlowPatchIn : register(t3, space0);
WTexture2D<float4> shallowWaterStateOut : register(u0, space1);
WTexture2D<float4> shallowWaterFlowPatchOut : register(u1, space1);
RWStructuredBuffer<int> shallowWaterMassExchangeBuffer : register(u2, space1);
RWStructuredBuffer<uint> simulationCountersBuffer : register(u3, space1);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b0, space2);
#else
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
RWStructuredBuffer<int> shallowWaterMassExchangeBuffer;
RWStructuredBuffer<uint> simulationCountersBuffer;
Texture2D<float4> shallowWaterStateIn;
Texture2D<float4> shallowWaterBedAndTurbidityTexture;
Texture2D<float4> shallowWaterFluxTexture;
Texture2D<float4> shallowWaterFlowPatchIn;
WTexture2D<float4> shallowWaterStateOut;
WTexture2D<float4> shallowWaterFlowPatchOut;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= unifiedFluidShallowWaterAtlasWidthCells ||
        threadIdentifier.y >= unifiedFluidShallowWaterAtlasHeightCells) {
        return;
    }

    const uint2 texelCoordinate = uint2(threadIdentifier.x, threadIdentifier.y);
    const int3 loadCoordinate = int3(int(threadIdentifier.x), int(threadIdentifier.y), 0);
    const float4 previousState = shallowWaterStateIn.Load(loadCoordinate);
    const float4 previousFlowPatch = shallowWaterFlowPatchIn.Load(loadCoordinate);
    const float stepDeltaSeconds = simulationUniforms.timingGravityAndAmbientTemperature.x;
    const uint ringIndex = threadIdentifier.x / unifiedFluidShallowWaterRingCellsPerSide;
    const uint ringStartX = ringIndex * unifiedFluidShallowWaterRingCellsPerSide;
    const uint localCellX = threadIdentifier.x - ringStartX;
    const uint localCellZ = threadIdentifier.y;
    const float cellSpacingMeters = max(simulationUniforms.currentRingOriginsSpacingAndReset[ringIndex].z, 0.25);

    if (stepDeltaSeconds <= 1.0e-6) {
        shallowWaterStateOut.Store(texelCoordinate, previousState);
        shallowWaterFlowPatchOut.Store(texelCoordinate, previousFlowPatch);
        if (ringIndex == 0u) {
            const uint depthFixed = uint(clamp(previousState.x * 100.0, 0.0, 1.0e6));
            if (depthFixed > 0u) {
                InterlockedAdd(simulationCountersBuffer[8u], depthFixed);
            }
        }
        return;
    }

    const float4 centerOutflow = shallowWaterFluxTexture.Load(loadCoordinate);
    const float inflowFromWest =
        (localCellX > 0u) ? shallowWaterFluxTexture.Load(int3(int(threadIdentifier.x) - 1, int(localCellZ), 0)).y : 0.0;
    const float inflowFromEast = (localCellX + 1u < unifiedFluidShallowWaterRingCellsPerSide)
                                     ? shallowWaterFluxTexture.Load(int3(int(threadIdentifier.x) + 1, int(localCellZ), 0)).x
                                     : 0.0;
    const float inflowFromNorth =
        (localCellZ > 0u) ? shallowWaterFluxTexture.Load(int3(int(threadIdentifier.x), int(localCellZ) - 1, 0)).w : 0.0;
    const float inflowFromSouth =
        (localCellZ + 1u < unifiedFluidShallowWaterRingCellsPerSide)
            ? shallowWaterFluxTexture.Load(int3(int(threadIdentifier.x), int(localCellZ) + 1, 0)).z
            : 0.0;

    const float totalInflow = inflowFromWest + inflowFromEast + inflowFromNorth + inflowFromSouth;
    const float totalOutflow = centerOutflow.x + centerOutflow.y + centerOutflow.z + centerOutflow.w;
    const float cellAreaSquareMeters = cellSpacingMeters * cellSpacingMeters;

    float massExchangeDepthDeltaMeters = 0.0;
    if (ringIndex == 0u) {
        const float4 currentRing = simulationUniforms.currentRingOriginsSpacingAndReset[0];
        const float4 previousRing = simulationUniforms.previousRingOriginsSpacingAndValid[0];
        const bool ringScrolled = currentRing.w < 0.5 && previousRing.w > 0.5;
        const int shiftX = ringScrolled ? int(round((currentRing.x - previousRing.x) / cellSpacingMeters)) : 0;
        const int shiftZ = ringScrolled ? int(round((currentRing.y - previousRing.y) / cellSpacingMeters)) : 0;
        const int previousCellX = int(localCellX) + shiftX;
        const int previousCellZ = int(localCellZ) + shiftZ;
        if (previousCellX >= 0 && previousCellX < int(unifiedFluidShallowWaterRingCellsPerSide) &&
            previousCellZ >= 0 && previousCellZ < int(unifiedFluidShallowWaterRingCellsPerSide)) {
            const uint ringZeroLinearIndex =
                uint(previousCellZ) * unifiedFluidShallowWaterRingCellsPerSide + uint(previousCellX);
            int exchangedFixedPoint = 0;
            InterlockedExchange(shallowWaterMassExchangeBuffer[ringZeroLinearIndex], 0, exchangedFixedPoint);
            massExchangeDepthDeltaMeters = float(exchangedFixedPoint) * (1.0 / unifiedFluidMassExchangeFixedPointScale);
        }
    }

    const float previousDepthMeters = max(previousState.x, 0.0);
    float updatedDepthMeters =
        max(previousDepthMeters + (stepDeltaSeconds / cellAreaSquareMeters) * (totalInflow - totalOutflow) +
                massExchangeDepthDeltaMeters,
            0.0);

    // Non-reflecting outer ring sponge relaxation only on the outermost 2 cells of Ring 2 to prevent rim reflections.
    const float4 bedData = shallowWaterBedAndTurbidityTexture.Load(loadCoordinate);
    if (ringIndex == 2u) {
        const uint edgeDistance =
            min(min(localCellX, unifiedFluidShallowWaterRingCellsPerSide - 1u - localCellX),
                min(localCellZ, unifiedFluidShallowWaterRingCellsPerSide - 1u - localCellZ));
        if (edgeDistance < 2u) {
            const float equilibriumDepthMeters = max(bedData.y - bedData.x, 0.0);
            updatedDepthMeters = lerp(updatedDepthMeters, equilibriumDepthMeters, saturate(stepDeltaSeconds * 2.0));
        }
    }

    // Reconstruct conservative horizontal velocity from average signed pipe discharge across cell width.
    const float netDischargeEast = 0.5 * ((inflowFromWest - centerOutflow.x) + (centerOutflow.y - inflowFromEast));
    const float netDischargeSouth = 0.5 * ((inflowFromNorth - centerOutflow.z) + (centerOutflow.w - inflowFromSouth));
    const float meanDepthMeters = max(0.5 * (previousDepthMeters + updatedDepthMeters), 0.02);
    float2 updatedVelocity = float2(netDischargeEast, netDischargeSouth) / (cellSpacingMeters * meanDepthMeters);
    const float maximumSpeedMetersPerSecond = 28.0;
    const float speedMagnitude = length(updatedVelocity);
    if (speedMagnitude > maximumSpeedMetersPerSecond) {
        updatedVelocity *= (maximumSpeedMetersPerSecond / speedMagnitude);
    }
    if (updatedDepthMeters < 1.0e-4) {
        updatedVelocity = float2(0.0, 0.0);
    }

    // Continuous radiative thermal cooling interpolated smoothly from data-driven catalog endpoints.
    float updatedTemperatureKelvin = max(previousState.w, 180.0);
    const float meltWeight = saturate(bedData.w);
    const float coolingRatePerSecond = max(lerp(simulationUniforms.materialOverrideThermalParameters.z,
                                                simulationUniforms.materialOverrideArrheniusParameters.w, meltWeight),
                                           0.0);
    const float ambientTemperatureKelvin = max(simulationUniforms.timingGravityAndAmbientTemperature.w, 180.0);
    if (coolingRatePerSecond > 1.0e-6 && updatedTemperatureKelvin > ambientTemperatureKelvin && updatedDepthMeters > 1.0e-4) {
        const float thinFilmCoolingBoost = 1.0 / max(sqrt(updatedDepthMeters), 0.25);
        const float normalizedExcess = saturate((updatedTemperatureKelvin - ambientTemperatureKelvin) / 1000.0);
        const float coolingDelta = coolingRatePerSecond * thinFilmCoolingBoost *
                                   (1.0 + 3.0 * normalizedExcess * normalizedExcess) *
                                   (updatedTemperatureKelvin - ambientTemperatureKelvin) * stepDeltaSeconds;
        updatedTemperatureKelvin = max(updatedTemperatureKelvin - coolingDelta, ambientTemperatureKelvin);
    }

    // Discrete vorticity & Froude turbulence drive physical whitewater foam advection (zero static hacks).
    const int westX = int(max(threadIdentifier.x, ringStartX + 1u) - 1u);
    const int eastX = int(min(threadIdentifier.x + 1u, ringStartX + unifiedFluidShallowWaterRingCellsPerSide - 1u));
    const int northZ = int(max(localCellZ, 1u) - 1u);
    const int southZ = int(min(localCellZ + 1u, unifiedFluidShallowWaterRingCellsPerSide - 1u));
    const float2 velocityWest = shallowWaterStateIn.Load(int3(westX, int(localCellZ), 0)).yz;
    const float2 velocityEast = shallowWaterStateIn.Load(int3(eastX, int(localCellZ), 0)).yz;
    const float2 velocityNorth = shallowWaterStateIn.Load(int3(int(threadIdentifier.x), northZ, 0)).yz;
    const float2 velocitySouth = shallowWaterStateIn.Load(int3(int(threadIdentifier.x), southZ, 0)).yz;
    const float southVelocityEastDerivative = (velocityEast.y - velocityWest.y) / (2.0 * cellSpacingMeters);
    const float eastVelocitySouthDerivative = (velocitySouth.x - velocityNorth.x) / (2.0 * cellSpacingMeters);
    const float vorticityMagnitude = abs(southVelocityEastDerivative - eastVelocitySouthDerivative);

    // Lagrangian Velocity-Advected Flow Patch displacement (wrapped modulo maximumPatchSpanMeters -> zero UV stretch!).
    const float maximumPatchSpanMeters = 6.0;
    float2 updatedPatchOffset = previousFlowPatch.xy + updatedVelocity * stepDeltaSeconds;
    updatedPatchOffset -= floor((updatedPatchOffset + maximumPatchSpanMeters) / (2.0 * maximumPatchSpanMeters)) *
                          (2.0 * maximumPatchSpanMeters);
    const float updatedSpeed = length(updatedVelocity);
    const float froudeNumber =
        updatedSpeed / sqrt(max(simulationUniforms.timingGravityAndAmbientTemperature.z * max(updatedDepthMeters, 0.02), 0.1));
    const float foamGeneration =
        saturate(smoothstep(0.65, 2.2, vorticityMagnitude) * 0.45 + smoothstep(0.95, 1.85, froudeNumber) * 0.55) *
        stepDeltaSeconds * 0.85;
    const float updatedFoamFraction = saturate(previousFlowPatch.w * exp(-stepDeltaSeconds * 0.45) + foamGeneration);

    shallowWaterStateOut.Store(
        texelCoordinate, float4(updatedDepthMeters, updatedVelocity.x, updatedVelocity.y, updatedTemperatureKelvin));
    shallowWaterFlowPatchOut.Store(
        texelCoordinate, float4(updatedPatchOffset.x, updatedPatchOffset.y, vorticityMagnitude, updatedFoamFraction));

    if (ringIndex == 0u) {
        const uint depthFixed = uint(clamp(updatedDepthMeters * 100.0, 0.0, 1.0e6));
        if (depthFixed > 0u) {
            InterlockedAdd(simulationCountersBuffer[8u], depthFixed);
        }
    }
}
