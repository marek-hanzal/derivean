// Live planetary cell update. The transport, atmosphere, energy, and final material writes commit together from one immutable input cell. (709 lines)
#include "simulation/PlanetMantleLayerState.slang"
#include "simulation/atmosphere/AtmosphereEnergyAccounting.slang"
#include "simulation/atmosphere/AtmosphereGeopotentialAccounting.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerTransportCommon.slang"
#include "simulation/atmosphere/PlanetAtmosphereTracerUniforms.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereColumnDriver.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereDiagnostics.slang"
#include "simulation/ContinuumViscosity.slang"
#include "simulation/math/CoriolisRotation.slang"
#include "simulation/DoubleSingleCommon.slang"
#include "simulation/insolation/AerosolSolarAttenuation.slang"
#include "simulation/insolation/SolarAngles.slang"
#include "simulation/interior/CrustDifferentiation.slang"
#include "simulation/interior/InteriorColumnStep.slang"
#include "simulation/interior/MantleConvection.slang"
#include "simulation/interior/MantleInlineDiffusion.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/radiation/BackgroundRadiativeExchange.slang"
#include "simulation/radiation/ColumnRadiativeBalance.slang"
#include "simulation/radiation/PhaseCoupledRadiativeBalance.slang"
#include "simulation/PlanetTemperatureRate.slang"

#include "simulation/planet/PlanetCellTopology.slang"

#include "simulation/planet/PlanetEdgeGeometry.slang"

#include "simulation/planet/PlanetCellState.slang"

struct PlanetEdgeFlux {
    float4 scalarAndNormalFluxes;
    float4 tangentialFlux;
};

struct CellUpdateUniforms {
    uint cellCount;
    float stepDeltaSeconds;
    float gravityMetersPerSecondSquared;
    float minimumTurbulentDragCoefficient;
    float spaceBackgroundTemperatureKelvin;
    float radiativeCoolingEnabledFlag;
    float coriolisSpinAngularVelocityRadiansPerSecond;
    float crustSolidusTemperatureKelvin;
    float4 sunDirectionAndSolarConstant;
    float4 interiorReservoirParameters;
    float4 interiorCrustParameters;
    float4 interiorConvectionParameters;
    float4 interiorPlumeParameters;
    float4 interiorTwoLayerParameters;
    float4 interiorRayleighBenardParameters;
    float4 interiorInverseHeatCapacitySplit;
    float4 interiorRayleighPhysicsParameters;
    float4 interiorDifferentiationDensityParameters;
    float4 interiorDifferentiationRateParameters;
    float4 interiorIsostasyParameters;
    float4 interiorIsostasyBoundsParameters;
    uint crustAgeWholeSecondsHigh;
    uint crustAgeWholeSecondsLow;
    uint crustAgeFractionalSeconds;
    float initialMantleSourceMassLow;
};

struct PlanetMantleDiffusionState {
    float4 upperAndLowerDoubleSingle;
    float4 broadDoubleSingleAndReserved;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CellUpdateUniforms> uniforms : register(b0, space2);
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms : register(b1, space2);
ConstantBuffer<PlanetAtmosphereTracerUniforms> tracerUniforms : register(b2, space2);
StructuredBuffer<PlanetCellTopology> planetTopologies : register(t0, space0);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t2, space0);
StructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes : register(t3, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t4, space0);
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesInput : register(t5, space0);
StructuredBuffer<PlanetMantleDiffusionState> planetMantleDiffusionIncrements : register(t6, space0);
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput : register(t7, space0);
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput : register(u0, space1);
RWStructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesOutput : register(u1, space1);
RWStructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesOutput : register(u2, space1);
// Bound via u3 strictly read-only (zero writes) to stay within SDL_GPU's 8-readonly storage buffer limit (#385).
RWStructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesReadOnly : register(u3, space1);
#else
ConstantBuffer<CellUpdateUniforms> uniforms;
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms;
ConstantBuffer<PlanetAtmosphereTracerUniforms> tracerUniforms;
StructuredBuffer<PlanetCellTopology> planetTopologies;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesInput;
StructuredBuffer<PlanetMantleDiffusionState> planetMantleDiffusionIncrements;
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput;
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput;
RWStructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesOutput;
RWStructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesOutput;
RWStructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesReadOnly;
#endif

[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    if (cellIndex >= uniforms.cellCount) {
        return;
    }

    const PlanetCellTopology topology = planetTopologies[cellIndex];
    const PlanetCellState currentState = planetCellStatesInput[cellIndex];
    const uint currentMaterialIndex = min(uint(currentState.substrateAndMaterial.z + 0.5), 127u);
    const uint thermoMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(currentState.doubleSingleLow.w, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    const uint edgeIndices[6] = {
        topology.incidentEdgesLow.x,
        topology.incidentEdgesLow.y,
        topology.incidentEdgesLow.z,
        topology.incidentEdgesLow.w,
        topology.incidentEdgesHigh.x,
        topology.incidentEdgesHigh.y,
    };
    const float edgeSigns[6] = {
        topology.incidentSignsLow.x,
        topology.incidentSignsLow.y,
        topology.incidentSignsLow.z,
        topology.incidentSignsLow.w,
        topology.incidentSignsHigh.x,
        topology.incidentSignsHigh.y,
    };

    const uint incidentCount = min(uint(topology.areaAndCounts.z + 0.5), 6u);
    float accumulatedVolumeFlux = 0.0;
    float accumulatedEnthalpyFlux = 0.0;
    float3 accumulatedMomentumFlux = float3(0.0, 0.0, 0.0);

    for (uint slotIndex = 0u; slotIndex < incidentCount; ++slotIndex) {
        const uint edgeIndex = edgeIndices[slotIndex];
        const float edgeSign = edgeSigns[slotIndex];
        const PlanetEdgeFlux flux = planetEdgeFluxes[edgeIndex];
        const PlanetEdgeGeometry edge = planetEdges[edgeIndex];

        accumulatedVolumeFlux -= edgeSign * flux.scalarAndNormalFluxes.x;
        accumulatedEnthalpyFlux -= edgeSign * flux.scalarAndNormalFluxes.y;

        if (edgeSign > 0.0) {
            accumulatedMomentumFlux -= flux.scalarAndNormalFluxes.z * edge.outwardFirst.xyz + flux.tangentialFlux.xyz;
        } else {
            accumulatedMomentumFlux -= flux.scalarAndNormalFluxes.w * edge.outwardSecond.xyz - flux.tangentialFlux.xyz;
        }
    }

    const float inverseArea = topology.directionAndInverseArea.w;
    const float stepSeconds = uniforms.stepDeltaSeconds;
    const float depthRate = accumulatedVolumeFlux * inverseArea;
    const float enthalpyRate = accumulatedEnthalpyFlux * inverseArea;

    const float updatedDepth = max(0.0, currentState.depthAndMomentum.x + stepSeconds * depthRate);
    const bool hasFluidColumn = updatedDepth > 0.0;
    const bool hadFluidColumn = currentState.depthAndMomentum.x > 0.0;
    const uint advectedMaterialIndex = hadFluidColumn ? currentMaterialIndex : thermoMaterialIndex;
    float conservedEnthalpyHigh = currentState.thermalAndRates.x;
    float conservedEnthalpyLow = currentState.doubleSingleLow.x;
    addDoubleSingleFastMathSafe(conservedEnthalpyHigh, conservedEnthalpyLow, stepSeconds * enthalpyRate);

    const float rawAdvectedSpecificEnthalpy = hasFluidColumn
        ? (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth : 0.0;
    const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
    const float clampedAdvectedSpecificEnthalpy = clamp(
        rawAdvectedSpecificEnthalpy,
        minimumSpecificEnthalpy,
        maximumSpecificEnthalpy
    );
    if (!hasFluidColumn || clampedAdvectedSpecificEnthalpy != rawAdvectedSpecificEnthalpy) {
        conservedEnthalpyHigh = updatedDepth * clampedAdvectedSpecificEnthalpy;
        conservedEnthalpyLow = 0.0;
    }

    // Slice 1 + 2 + 3 + #76: 3-regime Stefan-Boltzmann + solar insolation net radiative balance with 48-bit
    // double-single accounting so E_thermal + E_radiated - E_solar == E_0 holds across 60 Hz steps and +10y jumps.
    float cumulativeRadiatedHigh = currentState.radiativeBudget.x;
    float cumulativeRadiatedLow = currentState.doubleSingleLow.y;
    float cumulativeSolarHigh = currentState.radiativeBudget.w;
    float cumulativeSolarLow = currentState.doubleSingleLow.z;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.0);
    const float spaceSpecificEnthalpy = computeSpecificEnthalpyEquivalentKelvin(spaceTemperature, material);
    const float3 unitNormal = topology.directionAndInverseArea.xyz;
    float incomingShortwaveFlux = 0.0;

    const bool applyRadiativeCooling = uniforms.radiativeCoolingEnabledFlag > 0.5;
    PlanetAtmosphereCellState atmosphereState = planetAtmosphereCellStatesInput[cellIndex];
    const bool atmosphereEnabled = (atmosphereUniforms.atmosphereFlagsAndThermodynamics.x > 0.5);
    const float atmosphereSurfaceGravity = max(atmosphereUniforms.atmosphereGravityAndReserved.x, 0.0);
    if (atmosphereEnabled) {
        const float pendingOutgassingMass = max(0.0, atmosphereState.outgassingSourceAndInstantaneousFluxes.x);
        consumeAtmosphereOutgassingSourceGpu(atmosphereState);
        if (pendingOutgassingMass > 0.0) {
            const float2 initialSurfaceGeopotentialDoubleSingle = computeSurfaceGeopotentialDoubleSingleGpu(
                atmosphereSurfaceGravity, currentState.substrateAndMaterial.x, currentState.depthAndMomentum.x
            );
            recordAtmosphereOutgassedSurfaceGeopotentialGpu(
                atmosphereState, pendingOutgassingMass, initialSurfaceGeopotentialDoubleSingle
            );
        }
    }
    const float totalAtmosphereColumnMass =
        max(0.0, atmosphereState.layerColumnMassDoubleSingle.x + atmosphereState.layerColumnMassDoubleSingle.y) +
        max(0.0, atmosphereState.layerColumnMassDoubleSingle.z + atmosphereState.layerColumnMassDoubleSingle.w);
    const bool atmosphereActive = atmosphereEnabled && (totalAtmosphereColumnMass > 0.0);

    if (atmosphereActive) {
        uint liquidOpticalMaterialIndex = advectedMaterialIndex;
        uint solidOpticalMaterialIndex = advectedMaterialIndex;
        resolvePhaseOpticalMaterialIndices(
            thermoMaterialIndex,
            advectedMaterialIndex,
            materialTable,
            liquidOpticalMaterialIndex,
            solidOpticalMaterialIndex
        );
        const GpuMaterialParameters liquidOpticalMaterial = materialTable[liquidOpticalMaterialIndex];
        const GpuMaterialParameters solidOpticalMaterial = materialTable[solidOpticalMaterialIndex];
        float incidentSolarFlux = (uniforms.sunDirectionAndSolarConstant.w > 0.0)
            ? computeInstantaneousIncidentSolarFluxGpu(
                  unitNormal,
                  uniforms.sunDirectionAndSolarConstant.xyz,
                  uniforms.sunDirectionAndSolarConstant.w
              )
            : 0.0;
        if (tracerUniforms.tracerFlagsAndTimescales.x > 0.5 && incidentSolarFlux > 0.0) {
            const PlanetAtmosphereTracerCellState tracerState = planetAtmosphereTracerCellStatesReadOnly[cellIndex];
            const float lowerAirMass = max(0.0, atmosphereState.layerColumnMassDoubleSingle.x + atmosphereState.layerColumnMassDoubleSingle.y);
            const float upperAirMass = max(0.0, atmosphereState.layerColumnMassDoubleSingle.z + atmosphereState.layerColumnMassDoubleSingle.w);
            float2 effectiveLowerTracerMass, effectiveLowerTracerEnthalpy;
            float2 effectiveUpperTracerMass, effectiveUpperTracerEnthalpy;
            loadEffectiveSuspendedTracerLayerStateGpu(
                lowerAirMass, tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.xy,
                tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.zw,
                tracerState.pendingLayerTracerSources.x, tracerState.pendingLayerTracerSources.y,
                effectiveLowerTracerMass, effectiveLowerTracerEnthalpy
            );
            loadEffectiveSuspendedTracerLayerStateGpu(
                upperAirMass, tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.xy,
                tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.zw,
                tracerState.pendingLayerTracerSources.z, tracerState.pendingLayerTracerSources.w,
                effectiveUpperTracerMass, effectiveUpperTracerEnthalpy
            );
            const float tracerOpticalDepth = computeAtmosphereTracerOpticalDepthGpu(
                effectiveLowerTracerMass.x + effectiveLowerTracerMass.y,
                effectiveUpperTracerMass.x + effectiveUpperTracerMass.y,
                tracerUniforms.tracerOpticsAndBounds.x,
                tracerUniforms.tracerOpticsAndBounds.y
            );
            const float tracerSolarTransmittance = computeBeerLambertSolarTransmittanceGpu(
                tracerOpticalDepth, tracerUniforms.tracerOpticsAndBounds.w
            );
            incidentSolarFlux = applyBeerLambertSolarAttenuationGpu(incidentSolarFlux, tracerSolarTransmittance);
        }
        const float minimumEnthalpy = updatedDepth * min(spaceSpecificEnthalpy, minimumSpecificEnthalpy);
        const float maximumEnthalpy = updatedDepth * maximumSpecificEnthalpy;
        advanceTwoLayerAtmosphereColumnGpu(
            atmosphereUniforms,
            material,
            materialTable[advectedMaterialIndex],
            updatedDepth,
            computeSurfaceSolarAlbedoGpu(liquidOpticalMaterial),
            computeSurfaceSolarAlbedoGpu(solidOpticalMaterial),
            liquidOpticalMaterial.opticalSurfaceAndEmission.w,
            solidOpticalMaterial.opticalSurfaceAndEmission.w,
            incidentSolarFlux,
            applyRadiativeCooling,
            spaceTemperature,
            minimumEnthalpy,
            maximumEnthalpy,
            stepSeconds,
            4u,
            conservedEnthalpyHigh,
            conservedEnthalpyLow,
            atmosphereState,
            incomingShortwaveFlux
        );
    } else if (hasFluidColumn && (applyRadiativeCooling || uniforms.sunDirectionAndSolarConstant.w > 0.0)) {
        uint liquidOpticalMaterialIndex = advectedMaterialIndex;
        uint solidOpticalMaterialIndex = advectedMaterialIndex;
        resolvePhaseOpticalMaterialIndices(
            thermoMaterialIndex,
            advectedMaterialIndex,
            materialTable,
            liquidOpticalMaterialIndex,
            solidOpticalMaterialIndex
        );
        const GpuMaterialParameters liquidOpticalMaterial = materialTable[liquidOpticalMaterialIndex];
        const GpuMaterialParameters solidOpticalMaterial = materialTable[solidOpticalMaterialIndex];
        const float incidentSolarFlux = computeInstantaneousIncidentSolarFluxGpu(
            unitNormal,
            uniforms.sunDirectionAndSolarConstant.xyz,
            uniforms.sunDirectionAndSolarConstant.w
        );
        float netSpecificEnthalpyChange = 0.0;
        float absorbedSolarSpecificEnthalpy = 0.0;
        float radiatedSpecificEnthalpy = 0.0;
        computePhaseCoupledRadiativeBalanceGpu(
            clampedAdvectedSpecificEnthalpy,
            material,
            materialTable[advectedMaterialIndex],
            updatedDepth,
            incidentSolarFlux,
            computeSurfaceSolarAlbedoGpu(liquidOpticalMaterial),
            computeSurfaceSolarAlbedoGpu(solidOpticalMaterial),
            liquidOpticalMaterial.opticalSurfaceAndEmission.w,
            solidOpticalMaterial.opticalSurfaceAndEmission.w,
            applyRadiativeCooling,
            spaceTemperature,
            stepSeconds,
            netSpecificEnthalpyChange,
            absorbedSolarSpecificEnthalpy,
            radiatedSpecificEnthalpy
        );
        const float minimumEnthalpy = updatedDepth * min(spaceSpecificEnthalpy, minimumSpecificEnthalpy);
        const float maximumEnthalpy = updatedDepth * maximumSpecificEnthalpy;
        const float appliedAbsorbedSolar = applyDoubleSingleNetRadiativeBalance(
            conservedEnthalpyHigh,
            conservedEnthalpyLow,
            cumulativeRadiatedHigh,
            cumulativeRadiatedLow,
            cumulativeSolarHigh,
            cumulativeSolarLow,
            minimumEnthalpy,
            maximumEnthalpy,
            updatedDepth * netSpecificEnthalpyChange,
            updatedDepth * absorbedSolarSpecificEnthalpy,
            applyRadiativeCooling
        );
        const float heatCapacityInverse = material.heatCapacityAndConductivity.y;
        incomingShortwaveFlux = (heatCapacityInverse > 0.0 && stepSeconds > 0.0)
            ? appliedAbsorbedSolar / (heatCapacityInverse * stepSeconds)
            : 0.0;
    }

    // Slice 4.1 + 4.2b: 2-layer emergent Rayleigh-Benard mantle convection, 4-isotope radiogenic heating,
    // plume heat-pipe / conductive geothermal flux, and Stefan crustal growth before mandatory equilibration.
    float mantleDeltaHigh = currentState.interiorThermalState.x;
    float mantleDeltaLow = currentState.interiorThermalState.y;
    const PlanetMantleLayerState currentMantleLayer = planetMantleLayerStatesInput[cellIndex];
    float lowerMantleDeltaHigh = currentMantleLayer.lowerAndBroadState.x;
    float lowerMantleDeltaLow = currentMantleLayer.lowerAndBroadState.y;
    float broadUpperMantleDeltaHigh = currentMantleLayer.lowerAndBroadState.z;
    float broadUpperMantleDeltaLow = currentMantleLayer.lowerAndBroadState.w;

    const uint interiorFlags = uint(uniforms.interiorConvectionParameters.w + 0.5);
    const bool twoLayerMantleActive = ((interiorFlags & 1u) != 0u) && ((interiorFlags & 8u) != 0u);
    const bool mantleDiffusionAppliedExternally = ((interiorFlags & 32u) != 0u);
    const bool applyInlineLateralDiffusion =
        twoLayerMantleActive &&
        !mantleDiffusionAppliedExternally &&
        (uniforms.interiorPlumeParameters.w > 0.0 ||
         uniforms.interiorTwoLayerParameters.z > 0.0 ||
         uniforms.interiorTwoLayerParameters.w > 0.0);
    if (twoLayerMantleActive && mantleDiffusionAppliedExternally) {
        const PlanetMantleDiffusionState diffusionIncrement = planetMantleDiffusionIncrements[cellIndex];
        applyMantleDiffusionIncrements(
            diffusionIncrement.upperAndLowerDoubleSingle.xy, diffusionIncrement.upperAndLowerDoubleSingle.zw,
            diffusionIncrement.broadDoubleSingleAndReserved.xy,
            mantleDeltaHigh, mantleDeltaLow, lowerMantleDeltaHigh, lowerMantleDeltaLow,
            broadUpperMantleDeltaHigh, broadUpperMantleDeltaLow
        );
    } else if (applyInlineLateralDiffusion) {
        const float3 thermalDiffusivity = float3(uniforms.interiorPlumeParameters.w, uniforms.interiorTwoLayerParameters.zw);
        MantleEdgeFluxAccumulator accumulatedFlux;
        accumulatedFlux.upper = float2(0.0);
        accumulatedFlux.lower = float2(0.0);
        accumulatedFlux.broad = float2(0.0);
        for (uint slotIndex = 0u; slotIndex < incidentCount; ++slotIndex) {
            const PlanetEdgeGeometry edge = planetEdges[edgeIndices[slotIndex]];
            const PlanetCellState firstState = planetCellStatesInput[edge.firstCellIndex];
            const PlanetCellState secondState = planetCellStatesInput[edge.secondCellIndex];
            const PlanetMantleLayerState firstLayer = planetMantleLayerStatesInput[edge.firstCellIndex];
            const PlanetMantleLayerState secondLayer = planetMantleLayerStatesInput[edge.secondCellIndex];

            const float firstUpper = firstState.interiorThermalState.x + firstState.interiorThermalState.y;
            const float secondUpper = secondState.interiorThermalState.x + secondState.interiorThermalState.y;
            const float firstLower = firstLayer.lowerAndBroadState.x + firstLayer.lowerAndBroadState.y;
            const float secondLower = secondLayer.lowerAndBroadState.x + secondLayer.lowerAndBroadState.y;
            const float broadDifference =
                (firstLayer.lowerAndBroadState.z - secondLayer.lowerAndBroadState.z) +
                (firstLayer.lowerAndBroadState.w - secondLayer.lowerAndBroadState.w);

            accumulateMantleEdgeDiffusion(
                edge, edgeSigns[slotIndex], thermalDiffusivity,
                firstUpper, secondUpper, firstLower, secondLower, broadDifference, accumulatedFlux
            );
        }
        const float timeOverArea = stepSeconds * inverseArea;
        applyMantleDiffusionIncrements(
            accumulatedFlux.upper * timeOverArea, accumulatedFlux.lower * timeOverArea, accumulatedFlux.broad * timeOverArea,
            mantleDeltaHigh, mantleDeltaLow, lowerMantleDeltaHigh, lowerMantleDeltaLow,
            broadUpperMantleDeltaHigh, broadUpperMantleDeltaLow
        );
    }
    float replenishedUpperMantleFraction = 0.0;
    if (twoLayerMantleActive) {
        if (!mantleDiffusionAppliedExternally) {
            advanceBroadInhibitionRelaxationGpu(
                uniforms.interiorTwoLayerParameters,
                uniforms.interiorRayleighBenardParameters,
                mantleDeltaHigh,
                mantleDeltaLow,
                stepSeconds,
                broadUpperMantleDeltaHigh,
                broadUpperMantleDeltaLow
            );
        }
        advanceTwoLayerRayleighBenardVerticalExchangeGpu(
            uniforms.interiorReservoirParameters,
            uniforms.interiorTwoLayerParameters,
            uniforms.interiorRayleighBenardParameters,
            uniforms.interiorRayleighPhysicsParameters,
            broadUpperMantleDeltaHigh,
            broadUpperMantleDeltaLow,
            stepSeconds,
            mantleDeltaHigh,
            mantleDeltaLow,
            lowerMantleDeltaHigh,
            lowerMantleDeltaLow,
            replenishedUpperMantleFraction
        );
    }

    float crustThicknessMeters = currentState.interiorThermalState.z;
    float basalGeothermalFlux = 0.0;
    float cumulativeRadiogenicHigh = currentState.interiorEnergyLedger.x;
    float cumulativeRadiogenicLow = currentState.interiorEnergyLedger.y;
    float cumulativeGeothermalHigh = currentState.interiorEnergyLedger.z;
    float cumulativeGeothermalLow = currentState.interiorEnergyLedger.w;
    {
        const float minimumEnthalpy = updatedDepth * min(spaceSpecificEnthalpy, minimumSpecificEnthalpy);
        const float maximumEnthalpy = updatedDepth * maximumSpecificEnthalpy;
        advanceInteriorThermalColumnGpu(
            uniforms.interiorReservoirParameters,
            uniforms.interiorCrustParameters,
            uniforms.interiorConvectionParameters,
            uniforms.interiorPlumeParameters,
            uniforms.interiorTwoLayerParameters,
            uniforms.interiorInverseHeatCapacitySplit,
            uniforms.crustSolidusTemperatureKelvin,
            material,
            thermoMaterialIndex,
            updatedDepth,
            minimumEnthalpy,
            maximumEnthalpy,
            stepSeconds,
            conservedEnthalpyHigh,
            conservedEnthalpyLow,
            mantleDeltaHigh,
            mantleDeltaLow,
            crustThicknessMeters,
            basalGeothermalFlux,
            cumulativeRadiogenicHigh,
            cumulativeRadiogenicLow,
            cumulativeGeothermalHigh,
            cumulativeGeothermalLow
        );
        if (twoLayerMantleActive) {
            const float radiogenicDeltaKelvin = max(0.0, uniforms.interiorReservoirParameters.w);
            if (radiogenicDeltaKelvin > 0.0) {
                addDoubleSingleFastMathSafe(lowerMantleDeltaHigh, lowerMantleDeltaLow, radiogenicDeltaKelvin);
            }
        }
    }

    // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
    const float rawUpdatedSpecificEnthalpy = hasFluidColumn
        ? (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth : 0.0;
    const float equilibriumMinimumSpecificEnthalpy = min(spaceSpecificEnthalpy, minimumSpecificEnthalpy);
    const float updatedSpecificEnthalpy = clamp(
        rawUpdatedSpecificEnthalpy, equilibriumMinimumSpecificEnthalpy, maximumSpecificEnthalpy
    );
    // Dry columns retain the substrate state; a positive fluid column equilibrates from its enthalpy.
    float updatedTemperature = currentState.thermalAndRates.y;
    float updatedSolidFraction = currentState.substrateAndMaterial.y;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = updatedSolidFraction >= kRheologicalLockupSolidFraction;
    if (hasFluidColumn) {
        equilibratePhaseFromEnthalpy(
            updatedSpecificEnthalpy,
            material,
            thermoMaterialIndex,
            updatedTemperature,
            updatedSolidFraction,
            updatedMaterialIndex,
            isRheologicallyLocked
        );
        // Incoming fluid uses its thermodynamic parent when the previous cell was bare substrate.
        if (hadFluidColumn) {
            updatedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
                currentMaterialIndex,
                currentState.substrateAndMaterial.y,
                updatedMaterialIndex,
                isRheologicallyLocked, materialTable
            );
        }
    } else if (hadFluidColumn) {
        // Only the surface slot is stored while wet. Expose the parent rock or the default bedrock.
        const uint baseMaterialIndex = thermoMaterialIndex & 63u;
        updatedMaterialIndex = thermoMaterialIndex >= 64u
            ? ((baseMaterialIndex == kSilicateMagmaMaterialIndex) ? kBasaltMaterialIndex : baseMaterialIndex)
            : kBedrockMaterialIndex;
        updatedSolidFraction = 1.0;
        isRheologicallyLocked = true;
    }

    const float temperatureRate = computePlanetMeanTemperatureRate(
        float2(currentState.thermalAndRates.x, currentState.doubleSingleLow.x),
        currentState.depthAndMomentum.x,
        float2(conservedEnthalpyHigh, conservedEnthalpyLow),
        updatedDepth,
        rawUpdatedSpecificEnthalpy,
        equilibriumMinimumSpecificEnthalpy,
        maximumSpecificEnthalpy,
        stepSeconds,
        material
    );

    float3 updatedMomentum = float3(0.0, 0.0, 0.0);
    if (hasFluidColumn && !isRheologicallyLocked) {
        updatedMomentum = currentState.depthAndMomentum.yzw + stepSeconds * accumulatedMomentumFlux * inverseArea;
        updatedMomentum -= unitNormal * dot(updatedMomentum, unitNormal);

        // Slice 3: Energy-conserving tangent-plane Coriolis rotation by -2 * Omega * sin(latitude) * stepSeconds.
        if (uniforms.coriolisSpinAngularVelocityRadiansPerSecond > 0.0) {
            const float coriolisAngle =
                2.0 * uniforms.coriolisSpinAngularVelocityRadiansPerSecond * unitNormal.y * stepSeconds;
            float cosineAngle, sineAngle;
            computeCoriolisRotationCoefficients(coriolisAngle, cosineAngle, sineAngle);
            updatedMomentum = cosineAngle * updatedMomentum - sineAngle * cross(unitNormal, updatedMomentum);
        }

        const float viscosity = evaluateSuspensionViscosityPascalSeconds(
            material, thermoMaterialIndex, updatedTemperature, updatedSolidFraction
        );
        const float kinematicViscosity = viscosity * material.densityAndThermodynamics.y;
        // Retain the velocity and drag denominator floor independently of physical depth.
        const float inverseDepth = 1.0 / max(updatedDepth, 1.0e-3);
        const float flowSpeed = length(updatedMomentum) * inverseDepth;
        const float dragCoefficient = max(uniforms.minimumTurbulentDragCoefficient, material.dragAndTemperatureBounds.x);
        const float molecularDrag = 3.0 * kinematicViscosity * inverseDepth * inverseDepth;
        const float turbulentDrag = dragCoefficient * flowSpeed * inverseDepth;
        const float dampingScale = 1.0 / (1.0 + stepSeconds * (molecularDrag + turbulentDrag));
        updatedMomentum *= dampingScale;

        // Savage & Hutter (1989) Coulomb basal friction for granular materials.
        const float coulombTangent = material.dragAndTemperatureBounds.y;
        if (coulombTangent > 0.0 && flowSpeed > 0.0) {
            const float dampedSpeed = flowSpeed * dampingScale;
            const float coulombDeceleration = coulombTangent * uniforms.gravityMetersPerSecondSquared * stepSeconds;
            updatedMomentum *= (dampedSpeed <= coulombDeceleration) ? 0.0 : ((dampedSpeed - coulombDeceleration) / dampedSpeed);
        }
    }

    float updatedBedrockElevation = currentState.substrateAndMaterial.x;
    float3 crustAndLithosphereState = float3(
        currentMantleLayer.chemicalCrustAndFelsicFraction, currentMantleLayer.lithosphereThicknessMeters
    );
    uint3 crustAgeWords = uint3(currentMantleLayer.crustAgeWholeSecondsHigh, currentMantleLayer.crustAgeLowWords);
    float4 densityViscosityAndTopography = currentMantleLayer.densityViscosityAndTopography;
    float4 massConservationState = currentMantleLayer.massConservationState;
    float4 meltDepletionAndReplenishmentState = currentMantleLayer.meltDepletionAndReplenishmentState;
    float2 replenishedMeltDepletionState = currentMantleLayer.replenishedMeltDepletionState;
    advanceCrustalDifferentiationAndIsostasyGpu(
        uniforms.interiorReservoirParameters,
        uniforms.interiorCrustParameters,
        uniforms.interiorConvectionParameters,
        uniforms.interiorTwoLayerParameters,
        uniforms.interiorRayleighPhysicsParameters,
        uniforms.interiorDifferentiationDensityParameters,
        uniforms.initialMantleSourceMassLow,
        uniforms.interiorDifferentiationRateParameters,
        uniforms.interiorIsostasyParameters,
        uniforms.interiorIsostasyBoundsParameters,
        uniforms.crustSolidusTemperatureKelvin,
        currentState.interiorThermalState.z,
        crustThicknessMeters,
        updatedTemperature,
        updatedSolidFraction,
        isRheologicallyLocked,
        uniforms.interiorInverseHeatCapacitySplit.w,
        mantleDeltaHigh,
        mantleDeltaLow,
        replenishedUpperMantleFraction,
        stepSeconds,
        uint3(
            uniforms.crustAgeWholeSecondsHigh, uniforms.crustAgeWholeSecondsLow, uniforms.crustAgeFractionalSeconds
        ),
        crustAndLithosphereState,
        crustAgeWords,
        densityViscosityAndTopography,
        massConservationState,
        meltDepletionAndReplenishmentState,
        replenishedMeltDepletionState,
        updatedBedrockElevation,
        updatedMaterialIndex
    );
    if (atmosphereEnabled) {
        recordAtmosphereSurfaceBoundaryWorkGpu(
            atmosphereState,
            atmosphereSurfaceGravity,
            currentState.substrateAndMaterial.x,
            currentState.depthAndMomentum.x,
            updatedBedrockElevation,
            updatedDepth
        );
    }

    float outgoingLongwaveFlux = 0.0;
    if (atmosphereActive) {
        float surfaceNetLongwaveHeating = 0.0;
        float surfaceSensibleHeatFlux = 0.0;
        evaluateTwoLayerAtmosphereDiagnosticsGpu(
            atmosphereUniforms,
            atmosphereState,
            hasFluidColumn,
            materialTable[updatedMaterialIndex].opticalSurfaceAndEmission.w,
            updatedTemperature,
            spaceTemperature,
            applyRadiativeCooling,
            outgoingLongwaveFlux,
            surfaceNetLongwaveHeating,
            surfaceSensibleHeatFlux
        );
        atmosphereState.outgassingSourceAndInstantaneousFluxes.zw = float2(
            outgoingLongwaveFlux,
            surfaceSensibleHeatFlux
        );
    } else {
        outgoingLongwaveFlux = hasFluidColumn && applyRadiativeCooling
            ? computeOutgoingRadiativeFluxWattsPerSquareMeter(
                  materialTable[updatedMaterialIndex].opticalSurfaceAndEmission.w,
                  updatedTemperature,
                  spaceTemperature
              )
            : 0.0;
        if (atmosphereEnabled) {
            atmosphereState.outgassingSourceAndInstantaneousFluxes.zw = float2(outgoingLongwaveFlux, 0.0);
        }
    }

    PlanetCellState outputState;
    outputState.depthAndMomentum = float4(updatedDepth, updatedMomentum);
    outputState.thermalAndRates = float4(conservedEnthalpyHigh, updatedTemperature, depthRate, temperatureRate);
    outputState.substrateAndMaterial = float4(
        updatedBedrockElevation,
        updatedSolidFraction,
        float(updatedMaterialIndex),
        currentState.substrateAndMaterial.w
    );
    outputState.radiativeBudget = float4(
        cumulativeRadiatedHigh,
        outgoingLongwaveFlux,
        incomingShortwaveFlux,
        cumulativeSolarHigh
    );
    outputState.doubleSingleLow = float4(
        conservedEnthalpyLow,
        cumulativeRadiatedLow,
        cumulativeSolarLow,
        float(thermoMaterialIndex)
    );
    outputState.interiorThermalState = float4(
        mantleDeltaHigh,
        mantleDeltaLow,
        crustThicknessMeters,
        basalGeothermalFlux
    );
    outputState.interiorEnergyLedger = float4(
        cumulativeRadiogenicHigh,
        cumulativeRadiogenicLow,
        cumulativeGeothermalHigh,
        cumulativeGeothermalLow
    );
    planetCellStatesOutput[cellIndex] = outputState;
    PlanetMantleLayerState outputMantleLayer;
    outputMantleLayer.lowerAndBroadState = float4(
        lowerMantleDeltaHigh,
        lowerMantleDeltaLow,
        broadUpperMantleDeltaHigh,
        broadUpperMantleDeltaLow
    );
    outputMantleLayer.chemicalCrustAndFelsicFraction = crustAndLithosphereState.xy;
    outputMantleLayer.lithosphereThicknessMeters = crustAndLithosphereState.z;
    outputMantleLayer.crustAgeWholeSecondsHigh = crustAgeWords.x;
    outputMantleLayer.crustAgeLowWords = crustAgeWords.yz;
    outputMantleLayer.densityViscosityAndTopography = densityViscosityAndTopography;
    outputMantleLayer.massConservationState = massConservationState;
    outputMantleLayer.meltDepletionAndReplenishmentState = meltDepletionAndReplenishmentState;
    outputMantleLayer.replenishedMeltDepletionState = replenishedMeltDepletionState;
    planetMantleLayerStatesOutput[cellIndex] = outputMantleLayer;
    canonicalizePlanetAtmosphereCellStateGpu(atmosphereState);
    planetAtmosphereCellStatesOutput[cellIndex] = atmosphereState;
}
