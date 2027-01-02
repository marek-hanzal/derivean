// Layer A Pass 2: Conservative 2D Saint-Venant / Virtual Pipe Model outflow flux solver across all 3 clipmap rings
// with 100% data-driven Bingham-Papanastasiou viscoplastic yield gating, Arrhenius temperature-dependent viscosity
// drag, Manning bed friction, and exact positivity-preserving outflow clamping (h >= 0, exact mass conservation).
// References: O'Brien & Hodgins (1995); Mei, Decaudin & Hu (2007); Papanastasiou (1987) (docs/credits.md).
#include "unified-fluid/UnifiedFluidSharedTypes.slang"

#ifdef DERIVEAN_DXIL
Texture2D<float4> shallowWaterStateTexture : register(t0, space0);
Texture2D<float4> shallowWaterBedAndTurbidityTexture : register(t1, space0);
Texture2D<float4> shallowWaterRheologyTexture : register(t2, space0);
WTexture2D<float4> shallowWaterFluxOut : register(u0, space1);
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms : register(b0, space2);
#else
ConstantBuffer<UnifiedFluidSimulationUniforms> simulationUniforms;
Texture2D<float4> shallowWaterStateTexture;
Texture2D<float4> shallowWaterBedAndTurbidityTexture;
Texture2D<float4> shallowWaterRheologyTexture;
WTexture2D<float4> shallowWaterFluxOut;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    if (threadIdentifier.x >= unifiedFluidShallowWaterAtlasWidthCells ||
        threadIdentifier.y >= unifiedFluidShallowWaterAtlasHeightCells) {
        return;
    }

    const uint2 texelCoordinate = uint2(threadIdentifier.x, threadIdentifier.y);
    const float stepDeltaSeconds = simulationUniforms.timingGravityAndAmbientTemperature.x;
    if (stepDeltaSeconds <= 1.0e-6) {
        shallowWaterFluxOut.Store(texelCoordinate, float4(0.0, 0.0, 0.0, 0.0));
        return;
    }

    const uint ringIndex = threadIdentifier.x / unifiedFluidShallowWaterRingCellsPerSide;
    const uint ringStartX = ringIndex * unifiedFluidShallowWaterRingCellsPerSide;
    const uint ringEndX = ringStartX + unifiedFluidShallowWaterRingCellsPerSide - 1u;
    const uint localCellX = threadIdentifier.x - ringStartX;
    const uint localCellZ = threadIdentifier.y;
    const float cellSpacingMeters = max(simulationUniforms.currentRingOriginsSpacingAndReset[ringIndex].z, 0.25);
    const float gravityMetersPerSecondSquared = max(simulationUniforms.timingGravityAndAmbientTemperature.z, 0.1);

    const float4 centerState = shallowWaterStateTexture.Load(int3(int(threadIdentifier.x), int(threadIdentifier.y), 0));
    const float centerDepthMeters = max(centerState.x, 0.0);
    if (centerDepthMeters <= 1.0e-5) {
        shallowWaterFluxOut.Store(texelCoordinate, float4(0.0, 0.0, 0.0, 0.0));
        return;
    }

    const float4 centerBedData =
        shallowWaterBedAndTurbidityTexture.Load(int3(int(threadIdentifier.x), int(threadIdentifier.y), 0));
    const float4 centerRheology =
        shallowWaterRheologyTexture.Load(int3(int(threadIdentifier.x), int(threadIdentifier.y), 0));
    const float centerSurfaceMeters = centerBedData.x + centerDepthMeters;
    const float centerTemperatureKelvin = max(centerState.w, 180.0);

    const float referenceViscosityPascalSeconds = exp2(centerRheology.x);
    const float yieldStrengthPascals = max(centerRheology.y, 0.0);
    const float densityKilogramsPerCubicMeter = max(centerRheology.z * 1000.0, 100.0);
    const float meltWeight = saturate(centerBedData.w);
    const float solidusTemperatureKelvin = lerp(simulationUniforms.materialOverrideThermalParameters.w,
                                                simulationUniforms.meltMaterialThermalAndArrheniusParameters.w,
                                                meltWeight);
    const float activationTemperatureKelvin = max(lerp(simulationUniforms.materialOverrideArrheniusParameters.x,
                                                       simulationUniforms.meltMaterialThermalAndArrheniusParameters.x,
                                                       meltWeight),
                                                  0.0);
    const float liquidusTemperatureKelvin = max(lerp(simulationUniforms.materialOverrideArrheniusParameters.y,
                                                     simulationUniforms.meltMaterialThermalAndArrheniusParameters.y,
                                                     meltWeight),
                                                solidusTemperatureKelvin);
    const float referenceTemperatureKelvin = max(lerp(simulationUniforms.materialOverrideArrheniusParameters.z,
                                                      simulationUniforms.meltMaterialThermalAndArrheniusParameters.z,
                                                      meltWeight),
                                                 50.0);

    // Exact Bingham-Arrhenius plastic viscosity: yield stress tau_y is removed explicitly via yieldMobilization below
    // (tau_effective = max(tau_b - tau_y, 0)), so viscous shear resistance uses plastic Arrhenius viscosity eta(T).
    const float arrheniusDynamicViscosity = evaluateUniformArrheniusViscosity(
        referenceViscosityPascalSeconds, centerTemperatureKelvin, referenceTemperatureKelvin,
        activationTemperatureKelvin, solidusTemperatureKelvin, liquidusTemperatureKelvin);
    const float currentSpeedMetersPerSecond = length(centerState.yz);
    const float kinematicViscositySquareMetersPerSecond = arrheniusDynamicViscosity / densityKilogramsPerCubicMeter;

    // Virtual pipe cross-section acceleration + laminar Poiseuille / quadratic Manning drag (data-driven).
    const int westX = int(max(threadIdentifier.x, ringStartX + 1u) - 1u);
    const int eastX = int(min(threadIdentifier.x + 1u, ringEndX));
    const int northZ = int(max(localCellZ, 1u) - 1u);
    const int southZ = int(min(localCellZ + 1u, unifiedFluidShallowWaterRingCellsPerSide - 1u));

    const float surfaceWest = shallowWaterBedAndTurbidityTexture.Load(int3(westX, int(localCellZ), 0)).x +
                              max(shallowWaterStateTexture.Load(int3(westX, int(localCellZ), 0)).x, 0.0);
    const float surfaceEast = shallowWaterBedAndTurbidityTexture.Load(int3(eastX, int(localCellZ), 0)).x +
                              max(shallowWaterStateTexture.Load(int3(eastX, int(localCellZ), 0)).x, 0.0);
    const float surfaceNorth = shallowWaterBedAndTurbidityTexture.Load(int3(int(threadIdentifier.x), northZ, 0)).x +
                               max(shallowWaterStateTexture.Load(int3(int(threadIdentifier.x), northZ, 0)).x, 0.0);
    const float surfaceSouth = shallowWaterBedAndTurbidityTexture.Load(int3(int(threadIdentifier.x), southZ, 0)).x +
                               max(shallowWaterStateTexture.Load(int3(int(threadIdentifier.x), southZ, 0)).x, 0.0);

    const float headDropWest = (localCellX > 0u) ? max(centerSurfaceMeters - surfaceWest, 0.0) : 0.0;
    const float headDropEast =
        (localCellX + 1u < unifiedFluidShallowWaterRingCellsPerSide) ? max(centerSurfaceMeters - surfaceEast, 0.0) : 0.0;
    const float headDropNorth = (localCellZ > 0u) ? max(centerSurfaceMeters - surfaceNorth, 0.0) : 0.0;
    const float headDropSouth =
        (localCellZ + 1u < unifiedFluidShallowWaterRingCellsPerSide) ? max(centerSurfaceMeters - surfaceSouth, 0.0) : 0.0;

    // Continuous Bingham yield mobilization gated by local hydrostatic basal shear stress tau_b = rho * g * h * |dh/dx|.
    const float maximumSurfaceSlope =
        max(max(headDropWest, headDropEast), max(headDropNorth, headDropSouth)) / cellSpacingMeters;
    const float basalShearStressPascals =
        densityKilogramsPerCubicMeter * gravityMetersPerSecondSquared * centerDepthMeters * maximumSurfaceSlope;
    const float yieldMobilization = evaluateUniformBinghamMobilizationFactor(basalShearStressPascals, yieldStrengthPascals);

    // Pipe conductance: shallow-water wave speed bounded by CFL + viscous Poiseuille/Stokes resistance.
    const float effectiveDepthMeters = min(centerDepthMeters, cellSpacingMeters * 4.0);
    const float laminarDragDenominator =
        1.0 + (3.0 * kinematicViscositySquareMetersPerSecond * stepDeltaSeconds) /
                  max(effectiveDepthMeters * effectiveDepthMeters, 0.01);
    const float turbulentManningDenominator =
        1.0 + 0.025 * gravityMetersPerSecondSquared * currentSpeedMetersPerSecond * stepDeltaSeconds /
                  max(pow(max(effectiveDepthMeters, 0.02), 0.3333333), 0.25);
    const float dampingFactor = yieldMobilization / max(laminarDragDenominator * turbulentManningDenominator, 1.0);

    // Combine momentum advection + hydrostatic pressure gradient into directional pipe outflows [m^3/s].
    const float pipeGain = stepDeltaSeconds * gravityMetersPerSecondSquared * effectiveDepthMeters * dampingFactor;
    const float advectiveCarryWest = max(-centerState.y, 0.0) * effectiveDepthMeters * cellSpacingMeters * dampingFactor;
    const float advectiveCarryEast = max(centerState.y, 0.0) * effectiveDepthMeters * cellSpacingMeters * dampingFactor;
    const float advectiveCarryNorth = max(-centerState.z, 0.0) * effectiveDepthMeters * cellSpacingMeters * dampingFactor;
    const float advectiveCarrySouth = max(centerState.z, 0.0) * effectiveDepthMeters * cellSpacingMeters * dampingFactor;

    float fluxWest = (localCellX > 0u) ? (pipeGain * headDropWest + advectiveCarryWest) : 0.0;
    float fluxEast =
        (localCellX + 1u < unifiedFluidShallowWaterRingCellsPerSide) ? (pipeGain * headDropEast + advectiveCarryEast) : 0.0;
    float fluxNorth = (localCellZ > 0u) ? (pipeGain * headDropNorth + advectiveCarryNorth) : 0.0;
    float fluxSouth =
        (localCellZ + 1u < unifiedFluidShallowWaterRingCellsPerSide) ? (pipeGain * headDropSouth + advectiveCarrySouth) : 0.0;

    // Exact positivity-preserving outflow scaling factor K <= 1 (Mei, Decaudin & Hu 2007 Eq. 3): guarantees h >= 0.
    const float totalOutflowVolumeCubicMeters = (fluxWest + fluxEast + fluxNorth + fluxSouth) * stepDeltaSeconds;
    const float availableCellVolumeCubicMeters = centerDepthMeters * cellSpacingMeters * cellSpacingMeters * 0.96;
    const float scalingFactor =
        totalOutflowVolumeCubicMeters > availableCellVolumeCubicMeters && totalOutflowVolumeCubicMeters > 1.0e-8
            ? (availableCellVolumeCubicMeters / totalOutflowVolumeCubicMeters)
            : 1.0;

    shallowWaterFluxOut.Store(texelCoordinate, float4(fluxWest, fluxEast, fluxNorth, fluxSouth) * scalingFactor);
}
