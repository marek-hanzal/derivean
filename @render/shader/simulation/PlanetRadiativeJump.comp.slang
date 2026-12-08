// Deep-time planetary cell update. The interval forcing, atmosphere, mantle exchange, and committed material state use a single cell snapshot. (663 lines)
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
#include "simulation/DoubleSingleCommon.slang"
#include "simulation/insolation/AerosolSolarAttenuation.slang"
#include "simulation/insolation/SolarArcInsolation.slang"
#include "simulation/interior/CrustDifferentiation.slang"
#include "simulation/interior/InteriorColumnStep.slang"
#include "simulation/interior/MantleConvection.slang"
#include "simulation/interior/MantleInlineDiffusion.slang"
#include "simulation/interior/RadiogenicHeating.slang"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/radiation/BackgroundRadiativeExchange.slang"
#include "simulation/radiation/ColumnRadiativeBalance.slang"
#include "simulation/radiation/PhaseCoupledRadiativeBalance.slang"

#include "simulation/planet/PlanetCellTopology.slang"

#include "simulation/planet/PlanetEdgeGeometry.slang"

#include "simulation/planet/PlanetCellState.slang"

#define DERIVEAN_PLANET_RADIATIVE_JUMP
#include "simulation/radiation/RadiativeJumpUniforms.slang"
#undef DERIVEAN_PLANET_RADIATIVE_JUMP

struct PlanetMantleDiffusionState {
    float4 upperAndLowerDoubleSingle;
    float4 broadDoubleSingleAndReserved;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<RadiativeJumpUniforms> uniforms : register(b0, space2);
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms : register(b1, space2);
ConstantBuffer<PlanetAtmosphereTracerUniforms> tracerUniforms : register(b2, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
StructuredBuffer<PlanetCellTopology> planetTopology : register(t1, space0);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t2, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t3, space0);
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesInput : register(t4, space0);
StructuredBuffer<PlanetMantleDiffusionState> planetMantleDiffusionIncrements : register(t5, space0);
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput : register(t6, space0);
StructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesInput : register(t7, space0);
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput : register(u0, space1);
RWStructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesOutput : register(u1, space1);
RWStructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesOutput : register(u2, space1);
RWStructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesOutput : register(u3, space1);
#else
ConstantBuffer<RadiativeJumpUniforms> uniforms;
ConstantBuffer<PlanetAtmosphereUniforms> atmosphereUniforms;
ConstantBuffer<PlanetAtmosphereTracerUniforms> tracerUniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<PlanetCellTopology> planetTopology;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesInput;
StructuredBuffer<PlanetMantleDiffusionState> planetMantleDiffusionIncrements;
StructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesInput;
StructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesInput;
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput;
RWStructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesOutput;
RWStructuredBuffer<PlanetAtmosphereCellState> planetAtmosphereCellStatesOutput;
RWStructuredBuffer<PlanetAtmosphereTracerCellState> planetAtmosphereTracerCellStatesOutput;
#endif

[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    if (cellIndex >= uniforms.elementCount) {
        return;
    }

    PlanetCellState cellState = planetCellStatesInput[cellIndex];
    const PlanetMantleLayerState currentMantleLayer = planetMantleLayerStatesInput[cellIndex];
    PlanetAtmosphereCellState atmosphereState = planetAtmosphereCellStatesInput[cellIndex];
    PlanetAtmosphereTracerCellState tracerState = planetAtmosphereTracerCellStatesInput[cellIndex];
    if (uniforms.jumpDeltaSeconds <= 0.0) {
        planetCellStatesOutput[cellIndex] = cellState;
        planetMantleLayerStatesOutput[cellIndex] = currentMantleLayer;
        planetAtmosphereCellStatesOutput[cellIndex] = atmosphereState;
        planetAtmosphereTracerCellStatesOutput[cellIndex] = tracerState;
        return;
    }
    const uint interiorFlags = uint(uniforms.interiorConvectionParameters.w + 0.5);
    const bool enableGeothermalExchange = ((interiorFlags & 1u) != 0u);
    const bool applyRadiativeCooling = (uniforms.radiativeCoolingAndCrustSolidus.x > 0.5);
    const bool applySolarInsolation = uniforms.sunDirectionAndSolarConstant.w > 0.0;
    const bool atmosphereEnabled = (atmosphereUniforms.atmosphereFlagsAndThermodynamics.x > 0.5);
    const float atmosphereSurfaceGravity = max(atmosphereUniforms.atmosphereGravityAndReserved.x, 0.0);
    const bool tracerEnabled = atmosphereEnabled && (tracerUniforms.tracerFlagsAndTimescales.x > 0.5);
    if (atmosphereEnabled) {
        const float pendingOutgassingMass = max(0.0, atmosphereState.outgassingSourceAndInstantaneousFluxes.x);
        consumeAtmosphereOutgassingSourceGpu(atmosphereState);
        if (pendingOutgassingMass > 0.0) {
            const float2 initialSurfaceGeopotentialDoubleSingle = computeSurfaceGeopotentialDoubleSingleGpu(
                atmosphereSurfaceGravity, cellState.substrateAndMaterial.x, cellState.depthAndMomentum.x
            );
            recordAtmosphereOutgassedSurfaceGeopotentialGpu(
                atmosphereState, pendingOutgassingMass, initialSurfaceGeopotentialDoubleSingle
            );
        }
    }
    const float lowerAtmosphereColumnMass =
        max(0.0, atmosphereState.layerColumnMassDoubleSingle.x + atmosphereState.layerColumnMassDoubleSingle.y);
    const float upperAtmosphereColumnMass =
        max(0.0, atmosphereState.layerColumnMassDoubleSingle.z + atmosphereState.layerColumnMassDoubleSingle.w);
    const float totalAtmosphereColumnMass = lowerAtmosphereColumnMass + upperAtmosphereColumnMass;
    const bool atmosphereActive = atmosphereEnabled && (totalAtmosphereColumnMass > 0.0);
    if (tracerEnabled) {
        consumePendingTracerSourcesGpu(lowerAtmosphereColumnMass, upperAtmosphereColumnMass, tracerState);
    }
    if (!enableGeothermalExchange && !applyRadiativeCooling && !applySolarInsolation && !atmosphereActive) {
        // With no surface thermal forcing or active atmosphere the whole mantle is an insulated reservoir (#383 P3).
        applyRadiogenicMantleHeatingGpu(
            uniforms.interiorReservoirParameters.w,
            cellState.interiorThermalState.x,
            cellState.interiorThermalState.y,
            cellState.interiorEnergyLedger.x,
            cellState.interiorEnergyLedger.y
        );
        if (atmosphereEnabled) {
            atmosphereState.outgassingSourceAndInstantaneousFluxes.zw = float2(0.0, 0.0);
        }
        planetCellStatesOutput[cellIndex] = cellState;
        planetMantleLayerStatesOutput[cellIndex] = currentMantleLayer;
        planetAtmosphereCellStatesOutput[cellIndex] = atmosphereState;
        planetAtmosphereTracerCellStatesOutput[cellIndex] = tracerState;
        return;
    }
    const uint currentMaterialIndex = min(uint(cellState.substrateAndMaterial.z + 0.5), 127u);
    const uint thermoMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(cellState.doubleSingleLow.w, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    const float fluidDepthMeters = cellState.depthAndMomentum.x;
    const bool hasFluidColumn = fluidDepthMeters > 0.0;
    float enthalpyHigh = hasFluidColumn ? cellState.thermalAndRates.x : 0.0;
    float enthalpyLow = hasFluidColumn ? cellState.doubleSingleLow.x : 0.0;
    float radiatedHigh = cellState.radiativeBudget.x;
    float radiatedLow = cellState.doubleSingleLow.y;
    float solarHigh = cellState.radiativeBudget.w;
    float solarLow = cellState.doubleSingleLow.z;
    const float initialSpecificEnthalpy = hasFluidColumn ? (enthalpyHigh + enthalpyLow) / fluidDepthMeters : 0.0;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.0);
    const float effectiveFloorSpecificEnthalpy = computeSpecificEnthalpyEquivalentKelvin(
        min(spaceTemperature, material.dragAndTemperatureBounds.z),
        material
    );
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);

    const float3 unitNormal = planetTopology[cellIndex].directionAndInverseArea.xyz;
    const float minimumEnthalpy = fluidDepthMeters * effectiveFloorSpecificEnthalpy;
    const float maximumEnthalpy = fluidDepthMeters * maximumSpecificEnthalpy;
    float meanAbsorbedSolarFlux = 0.0;
    float continuousIncidentSolarFlux = 0.0;

    if (atmosphereActive) {
        uint liquidOpticalSlot = currentMaterialIndex;
        uint solidOpticalSlot = currentMaterialIndex;
        resolvePhaseOpticalMaterialIndices(
            thermoMaterialIndex,
            currentMaterialIndex,
            materialTable,
            liquidOpticalSlot,
            solidOpticalSlot
        );
        const GpuMaterialParameters liquidOpticalMaterial = materialTable[liquidOpticalSlot];
        const GpuMaterialParameters solidOpticalMaterial = materialTable[solidOpticalSlot];
        if (applySolarInsolation) {
            continuousIncidentSolarFlux = computeContinuousArcIncidentSolarFluxGpu(
                unitNormal,
                uniforms.sunDirectionAndSolarConstant,
                uniforms.solarArcPhaseParameters,
                uniforms.solarArcGeometryParameters
            );
            if (tracerEnabled && continuousIncidentSolarFlux > 0.0) {
                const float initialLowerSuspendedTracerMass = max(
                    0.0,
                    tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.x +
                        tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.y
                );
                const float initialUpperSuspendedTracerMass = max(
                    0.0,
                    tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.x +
                        tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.y
                );
                const float meanSolarTransmittance = computeTimeAveragedBeerLambertSolarTransmittanceGpu(
                    initialLowerSuspendedTracerMass,
                    initialUpperSuspendedTracerMass,
                    tracerUniforms.tracerOpticsAndBounds.x,
                    tracerUniforms.tracerOpticsAndBounds.y,
                    tracerUniforms.tracerFlagsAndTimescales.y,
                    tracerUniforms.tracerFlagsAndTimescales.z,
                    tracerUniforms.tracerOpticsAndBounds.w,
                    uniforms.jumpDeltaSeconds
                );
                continuousIncidentSolarFlux =
                    applyBeerLambertSolarAttenuationGpu(continuousIncidentSolarFlux, meanSolarTransmittance);
            }
        }
        advanceTwoLayerAtmosphereColumnGpu(
            atmosphereUniforms,
            material,
            material,
            fluidDepthMeters,
            computeSurfaceSolarAlbedoGpu(liquidOpticalMaterial),
            computeSurfaceSolarAlbedoGpu(solidOpticalMaterial),
            liquidOpticalMaterial.opticalSurfaceAndEmission.w,
            solidOpticalMaterial.opticalSurfaceAndEmission.w,
            continuousIncidentSolarFlux,
            applyRadiativeCooling,
            spaceTemperature,
            minimumEnthalpy,
            maximumEnthalpy,
            uniforms.jumpDeltaSeconds,
            16u,
            enthalpyHigh,
            enthalpyLow,
            atmosphereState,
            meanAbsorbedSolarFlux
        );
    } else if (hasFluidColumn && (applyRadiativeCooling || applySolarInsolation)) {
        uint liquidOpticalSlot = currentMaterialIndex;
        uint solidOpticalSlot = currentMaterialIndex;
        resolvePhaseOpticalMaterialIndices(
            thermoMaterialIndex,
            currentMaterialIndex,
            materialTable,
            liquidOpticalSlot,
            solidOpticalSlot
        );
        const GpuMaterialParameters liquidOpticalMaterial = materialTable[liquidOpticalSlot];
        const GpuMaterialParameters solidOpticalMaterial = materialTable[solidOpticalSlot];
        const float liquidAlbedo = computeSurfaceSolarAlbedoGpu(liquidOpticalMaterial);
        const float solidAlbedo = computeSurfaceSolarAlbedoGpu(solidOpticalMaterial);
        const float liquidThermalEmissivity = liquidOpticalMaterial.opticalSurfaceAndEmission.w;
        const float solidThermalEmissivity = solidOpticalMaterial.opticalSurfaceAndEmission.w;
        const float incidentSolarFlux = computeContinuousArcIncidentSolarFluxGpu(
            unitNormal,
            uniforms.sunDirectionAndSolarConstant,
            uniforms.solarArcPhaseParameters,
            uniforms.solarArcGeometryParameters
        );

        float netDeltaTheta = 0.0;
        float absorbedSolarTheta = 0.0;
        float radiatedTheta = 0.0;
        computePhaseCoupledRadiativeBalanceGpu(
            initialSpecificEnthalpy,
            material,
            material,
            fluidDepthMeters,
            incidentSolarFlux,
            liquidAlbedo,
            solidAlbedo,
            liquidThermalEmissivity,
            solidThermalEmissivity,
            applyRadiativeCooling,
            spaceTemperature,
            uniforms.jumpDeltaSeconds,
            netDeltaTheta,
            absorbedSolarTheta,
            radiatedTheta
        );
        const float appliedAbsorbedSolar = applyDoubleSingleNetRadiativeBalance(
            enthalpyHigh,
            enthalpyLow,
            radiatedHigh,
            radiatedLow,
            solarHigh,
            solarLow,
            minimumEnthalpy,
            maximumEnthalpy,
            fluidDepthMeters * netDeltaTheta,
            fluidDepthMeters * absorbedSolarTheta,
            applyRadiativeCooling
        );
        meanAbsorbedSolarFlux =
            (material.heatCapacityAndConductivity.y > 0.0 && uniforms.jumpDeltaSeconds > 0.0)
                ? appliedAbsorbedSolar / (material.heatCapacityAndConductivity.y * uniforms.jumpDeltaSeconds)
                : 0.0;
    }

    // Slice 4.1 + 4.2b: Race-free antisymmetric 2-layer lateral diffusion on SCVT edges + Helmholtz inhibition +
    // Rayleigh-Benard vertical plume conduit exchange + 4-isotope radiogenic decay + heat-pipe & Stefan crust growth.
    float mantleDeltaHigh = cellState.interiorThermalState.x;
    float mantleDeltaLow = cellState.interiorThermalState.y;
    float lowerMantleDeltaHigh = currentMantleLayer.lowerAndBroadState.x;
    float lowerMantleDeltaLow = currentMantleLayer.lowerAndBroadState.y;
    float broadUpperMantleDeltaHigh = currentMantleLayer.lowerAndBroadState.z;
    float broadUpperMantleDeltaLow = currentMantleLayer.lowerAndBroadState.w;

    const bool twoLayerMantleActive = enableGeothermalExchange && ((interiorFlags & 8u) != 0u);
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
        const PlanetCellTopology topology = planetTopology[cellIndex];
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
        const float selfUpperTemperature = cellState.interiorThermalState.x + cellState.interiorThermalState.y;
        const float selfLowerTemperature =
            currentMantleLayer.lowerAndBroadState.x + currentMantleLayer.lowerAndBroadState.y;
        const float2 selfBroadState = currentMantleLayer.lowerAndBroadState.zw;
        const float3 thermalDiffusivity = float3(uniforms.interiorPlumeParameters.w, uniforms.interiorTwoLayerParameters.zw);
        MantleEdgeFluxAccumulator accumulatedFlux;
        accumulatedFlux.upper = float2(0.0);
        accumulatedFlux.lower = float2(0.0);
        accumulatedFlux.broad = float2(0.0);
        for (uint slotIndex = 0u; slotIndex < incidentCount; ++slotIndex) {
            const PlanetEdgeGeometry edge = planetEdges[edgeIndices[slotIndex]];
            const bool isCurrentCellFirst = (edge.firstCellIndex == cellIndex);
            const uint neighborCellIndex = isCurrentCellFirst ? edge.secondCellIndex : edge.firstCellIndex;
            const float2 neighborUpperThermal = planetCellStatesInput[neighborCellIndex].interiorThermalState.xy;
            const float4 neighborLowerAndBroad = planetMantleLayerStatesInput[neighborCellIndex].lowerAndBroadState;

            const float neighborUpperTemperature = neighborUpperThermal.x + neighborUpperThermal.y;
            const float neighborLowerTemperature = neighborLowerAndBroad.x + neighborLowerAndBroad.y;
            const float firstUpper = isCurrentCellFirst ? selfUpperTemperature : neighborUpperTemperature;
            const float secondUpper = isCurrentCellFirst ? neighborUpperTemperature : selfUpperTemperature;
            const float firstLower = isCurrentCellFirst ? selfLowerTemperature : neighborLowerTemperature;
            const float secondLower = isCurrentCellFirst ? neighborLowerTemperature : selfLowerTemperature;
            const float2 firstBroadState = isCurrentCellFirst ? selfBroadState : neighborLowerAndBroad.zw;
            const float2 secondBroadState = isCurrentCellFirst ? neighborLowerAndBroad.zw : selfBroadState;
            const float broadDifference =
                (firstBroadState.x - secondBroadState.x) +
                (firstBroadState.y - secondBroadState.y);

            accumulateMantleEdgeDiffusion(
                edge, edgeSigns[slotIndex], thermalDiffusivity,
                firstUpper, secondUpper, firstLower, secondLower, broadDifference, accumulatedFlux
            );
        }
        const float timeOverArea = uniforms.jumpDeltaSeconds * topology.directionAndInverseArea.w;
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
                uniforms.jumpDeltaSeconds,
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
            uniforms.jumpDeltaSeconds,
            mantleDeltaHigh,
            mantleDeltaLow,
            lowerMantleDeltaHigh,
            lowerMantleDeltaLow,
            replenishedUpperMantleFraction
        );
    }
    const float previousConductiveLidMeters = cellState.interiorThermalState.z;
    float crustThicknessMeters = previousConductiveLidMeters;
    float basalGeothermalFlux = 0.0;
    float cumulativeRadiogenicHigh = cellState.interiorEnergyLedger.x;
    float cumulativeRadiogenicLow = cellState.interiorEnergyLedger.y;
    float cumulativeGeothermalHigh = cellState.interiorEnergyLedger.z;
    float cumulativeGeothermalLow = cellState.interiorEnergyLedger.w;
    advanceInteriorThermalColumnGpu(
        uniforms.interiorReservoirParameters,
        uniforms.interiorCrustParameters,
        uniforms.interiorConvectionParameters,
        uniforms.interiorPlumeParameters,
        uniforms.interiorTwoLayerParameters,
        uniforms.interiorInverseHeatCapacitySplit,
        uniforms.radiativeCoolingAndCrustSolidus.y,
        material,
        thermoMaterialIndex,
        fluidDepthMeters,
        minimumEnthalpy,
        maximumEnthalpy,
        uniforms.jumpDeltaSeconds,
        enthalpyHigh,
        enthalpyLow,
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

    // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
    float updatedSpecificEnthalpy = 0.0;
    float updatedTemperature = cellState.thermalAndRates.y;
    float updatedSolidFraction = cellState.substrateAndMaterial.y;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = updatedSolidFraction >= kRheologicalLockupSolidFraction;
    if (hasFluidColumn) {
        updatedSpecificEnthalpy = clamp(
            (enthalpyHigh + enthalpyLow) / fluidDepthMeters,
            effectiveFloorSpecificEnthalpy,
            maximumSpecificEnthalpy
        );
        equilibratePhaseFromEnthalpy(
            updatedSpecificEnthalpy,
            material,
            thermoMaterialIndex,
            updatedTemperature,
            updatedSolidFraction,
            updatedMaterialIndex,
            isRheologicallyLocked
        );
        updatedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
            currentMaterialIndex,
            cellState.substrateAndMaterial.y,
            updatedMaterialIndex,
            isRheologicallyLocked, materialTable
        );
    }

    if (!hasFluidColumn || isRheologicallyLocked) {
        cellState.depthAndMomentum.yzw = float3(0.0, 0.0, 0.0);
    }
    float updatedBedrockElevation = cellState.substrateAndMaterial.x;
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
        uniforms.radiativeCoolingAndCrustSolidus.y,
        previousConductiveLidMeters,
        crustThicknessMeters,
        updatedTemperature,
        updatedSolidFraction,
        isRheologicallyLocked,
        uniforms.interiorInverseHeatCapacitySplit.w,
        mantleDeltaHigh,
        mantleDeltaLow,
        replenishedUpperMantleFraction,
        uniforms.jumpDeltaSeconds,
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
            cellState.substrateAndMaterial.x,
            cellState.depthAndMomentum.x,
            updatedBedrockElevation,
            fluidDepthMeters
        );
    }

    float outgoingFlux = 0.0;
    float instantaneousSurfaceNetFlux = 0.0;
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
            outgoingFlux,
            surfaceNetLongwaveHeating,
            surfaceSensibleHeatFlux
        );
        atmosphereState.outgassingSourceAndInstantaneousFluxes.zw = float2(
            outgoingFlux,
            surfaceSensibleHeatFlux
        );
        float surfaceAbsorbedShortwaveFlux = 0.0;
        if (hasFluidColumn && continuousIncidentSolarFlux > 0.0) {
            const TwoLayerOpticalPropertiesGpu postStepOpticalProperties = evaluateTwoLayerOpticalPropertiesGpu(
                max(0.0, atmosphereState.layerColumnMassDoubleSingle.x + atmosphereState.layerColumnMassDoubleSingle.y),
                max(0.0, atmosphereState.layerColumnMassDoubleSingle.z + atmosphereState.layerColumnMassDoubleSingle.w),
                max(atmosphereUniforms.atmosphereOpticalParameters.x, 0.0),
                max(atmosphereUniforms.atmosphereOpticalParameters.y, 0.0)
            );
            const TwoLayerShortwaveAbsorptionGpu postStepShortwave = evaluateTwoLayerShortwaveAbsorptionGpu(
                postStepOpticalProperties,
                computeSurfaceSolarAlbedoGpu(materialTable[updatedMaterialIndex]),
                continuousIncidentSolarFlux
            );
            surfaceAbsorbedShortwaveFlux = postStepShortwave.surfaceAbsorbedShortwaveWattsPerSquareMeter;
        }
        instantaneousSurfaceNetFlux =
            surfaceAbsorbedShortwaveFlux + surfaceNetLongwaveHeating - surfaceSensibleHeatFlux + basalGeothermalFlux;
    } else {
        outgoingFlux = hasFluidColumn && applyRadiativeCooling
            ? computeOutgoingRadiativeFluxWattsPerSquareMeter(
                  materialTable[updatedMaterialIndex].opticalSurfaceAndEmission.w,
                  updatedTemperature,
                  spaceTemperature
              )
            : 0.0;
        if (atmosphereEnabled) {
            atmosphereState.outgassingSourceAndInstantaneousFluxes.zw = float2(outgoingFlux, 0.0);
        }
        instantaneousSurfaceNetFlux = meanAbsorbedSolarFlux + basalGeothermalFlux - outgoingFlux;
    }
    const float instantaneousEnthalpyRate = hasFluidColumn
        ? instantaneousSurfaceNetFlux * material.heatCapacityAndConductivity.y / fluidDepthMeters
        : 0.0;
    const float instantaneousNetRate = computeTemperatureRateFromEnthalpyRate(
        updatedSpecificEnthalpy,
        instantaneousEnthalpyRate,
        material
    );

    cellState.thermalAndRates.x = enthalpyHigh;
    cellState.thermalAndRates.y = updatedTemperature;
    cellState.thermalAndRates.w = instantaneousNetRate;
    cellState.substrateAndMaterial.x = updatedBedrockElevation;
    cellState.substrateAndMaterial.y = updatedSolidFraction;
    cellState.substrateAndMaterial.z = float(updatedMaterialIndex);
    cellState.radiativeBudget.x = radiatedHigh;
    cellState.radiativeBudget.y = outgoingFlux;
    cellState.radiativeBudget.z = meanAbsorbedSolarFlux;
    cellState.radiativeBudget.w = solarHigh;
    cellState.doubleSingleLow.x = enthalpyLow;
    cellState.doubleSingleLow.y = radiatedLow;
    cellState.doubleSingleLow.z = solarLow;
    cellState.doubleSingleLow.w = float(thermoMaterialIndex);
    cellState.interiorThermalState = float4(
        mantleDeltaHigh,
        mantleDeltaLow,
        crustThicknessMeters,
        basalGeothermalFlux
    );
    cellState.interiorEnergyLedger = float4(
        cumulativeRadiogenicHigh,
        cumulativeRadiogenicLow,
        cumulativeGeothermalHigh,
        cumulativeGeothermalLow
    );
    planetCellStatesOutput[cellIndex] = cellState;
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
    if (tracerEnabled) {
        float2 lowerSuspendedMass = tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.xy;
        float2 lowerSuspendedEnthalpy = tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle.zw;
        float2 upperSuspendedMass = tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.xy;
        float2 upperSuspendedEnthalpy = tracerState.upperSuspendedMassAndEnthalpyDoubleSingle.zw;
        float2 lowerDepositedMass = tracerState.lowerDepositedMassAndEnthalpyDoubleSingle.xy;
        float2 lowerDepositedEnthalpy = tracerState.lowerDepositedMassAndEnthalpyDoubleSingle.zw;
        float2 upperRemovedMass = tracerState.upperRemovedMassAndEnthalpyDoubleSingle.xy;
        float2 upperRemovedEnthalpy = tracerState.upperRemovedMassAndEnthalpyDoubleSingle.zw;
        applyConservativeTracerRemovalGpu(
            uniforms.jumpDeltaSeconds, tracerUniforms.tracerFlagsAndTimescales.y,
            lowerSuspendedMass, lowerSuspendedEnthalpy, lowerDepositedMass, lowerDepositedEnthalpy
        );
        applyConservativeTracerRemovalGpu(
            uniforms.jumpDeltaSeconds, tracerUniforms.tracerFlagsAndTimescales.z,
            upperSuspendedMass, upperSuspendedEnthalpy, upperRemovedMass, upperRemovedEnthalpy
        );
        tracerState.lowerSuspendedMassAndEnthalpyDoubleSingle = float4(lowerSuspendedMass, lowerSuspendedEnthalpy);
        tracerState.upperSuspendedMassAndEnthalpyDoubleSingle = float4(upperSuspendedMass, upperSuspendedEnthalpy);
        tracerState.lowerDepositedMassAndEnthalpyDoubleSingle = float4(lowerDepositedMass, lowerDepositedEnthalpy);
        tracerState.upperRemovedMassAndEnthalpyDoubleSingle = float4(upperRemovedMass, upperRemovedEnthalpy);
    }

    planetMantleLayerStatesOutput[cellIndex] = outputMantleLayer;
    canonicalizePlanetAtmosphereCellStateGpu(atmosphereState);
    planetAtmosphereCellStatesOutput[cellIndex] = atmosphereState;
    canonicalizePlanetAtmosphereTracerCellStateGpu(tracerState);
    planetAtmosphereTracerCellStatesOutput[cellIndex] = tracerState;
}
