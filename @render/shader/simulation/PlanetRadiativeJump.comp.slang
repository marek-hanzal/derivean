// Cohesive ping-pong deep-time planetary radiative + solar + 2-layer Rayleigh-Benard mantle convection + Slice 4.3 differentiation/isostasy shader (538 lines).
#include "simulation/PlanetMantleLayerState.slang"
#include "simulation/InteriorThermalCommon.slang"
#include "simulation/SolarInsolationCommon.slang"

struct PlanetCellTopology {
    float4 directionAndInverseArea;
    float4 areaAndCounts;
    uint4 incidentEdgesLow;
    uint4 incidentEdgesHigh;
    float4 incidentSignsLow;
    float4 incidentSignsHigh;
};

struct PlanetEdgeGeometry {
    uint firstCellIndex;
    uint secondCellIndex;
    float edgeLengthMeters;
    float centerDistanceMeters;
    float4 outwardFirst;
    float4 outwardSecond;
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget;
    float4 doubleSingleLow;
    float4 interiorThermalState;
    float4 interiorEnergyLedger;
};

struct RadiativeJumpUniforms {
    uint elementCount;
    float jumpDeltaSeconds;
    float spaceBackgroundTemperatureKelvin;
    float thermalMixedLayerReferenceDepthMeters;
    float4 sunDirectionAndSolarConstant;
    float4 solarArcPhaseParameters;
    float4 solarArcGeometryParameters;
    float4 surfaceAnchorDirection;
    float4 interiorReservoirParameters;
    float4 interiorCrustParameters;
    float4 interiorConvectionParameters;
    float4 surfaceInteriorAnchorState;
    float4 interiorPlumeParameters;
    float4 interiorTwoLayerParameters;
    float4 interiorRayleighBenardParameters;
    float4 interiorInverseHeatCapacitySplit;
    float4 interiorRayleighPhysicsParameters;
    float4 interiorDifferentiationDensityParameters;
    float4 interiorDifferentiationRateParameters;
    float4 interiorIsostasyParameters;
    float4 interiorIsostasyBoundsParameters;
    uint4 crustAgeDurationWords;
};

struct PlanetMantleDiffusionState {
    float4 upperAndLowerDoubleSingle;
    float4 broadDoubleSingleAndReserved;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<RadiativeJumpUniforms> uniforms : register(b0, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
StructuredBuffer<PlanetCellTopology> planetTopology : register(t1, space0);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t2, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t3, space0);
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesInput : register(t4, space0);
StructuredBuffer<PlanetMantleDiffusionState> planetMantleDiffusionIncrements : register(t5, space0);
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput : register(u0, space1);
RWStructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesOutput : register(u1, space1);
#else
ConstantBuffer<RadiativeJumpUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<PlanetCellTopology> planetTopology;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesInput;
StructuredBuffer<PlanetMantleDiffusionState> planetMantleDiffusionIncrements;
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput;
RWStructuredBuffer<PlanetMantleLayerState> planetMantleLayerStatesOutput;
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
    if (uniforms.jumpDeltaSeconds <= 0.0) {
        planetCellStatesOutput[cellIndex] = cellState;
        planetMantleLayerStatesOutput[cellIndex] = currentMantleLayer;
        return;
    }
    const uint interiorFlags = uint(uniforms.interiorConvectionParameters.w + 0.5);
    const bool enableGeothermalExchange = ((interiorFlags & 1u) != 0u);
    const bool applyRadiativeCooling = (uniforms.surfaceAnchorDirection.w > 0.5);
    const bool applySolarInsolation = uniforms.sunDirectionAndSolarConstant.w > 0.0;
    if (!enableGeothermalExchange && !applyRadiativeCooling && !applySolarInsolation) {
        // With no surface thermal forcing the whole mantle is an insulated reservoir.
        applyRadiogenicMantleHeatingGpu(
            uniforms.interiorReservoirParameters.w,
            cellState.interiorThermalState.x,
            cellState.interiorThermalState.y,
            cellState.interiorEnergyLedger.x,
            cellState.interiorEnergyLedger.y
        );
        planetCellStatesOutput[cellIndex] = cellState;
        planetMantleLayerStatesOutput[cellIndex] = currentMantleLayer;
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

    if (hasFluidColumn && (applyRadiativeCooling || applySolarInsolation)) {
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
        if (diffusionIncrement.upperAndLowerDoubleSingle.x != 0.0) {
            addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, diffusionIncrement.upperAndLowerDoubleSingle.x);
        }
        if (diffusionIncrement.upperAndLowerDoubleSingle.y != 0.0) {
            addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, diffusionIncrement.upperAndLowerDoubleSingle.y);
        }
        if (diffusionIncrement.upperAndLowerDoubleSingle.z != 0.0) {
            addDoubleSingleFastMathSafe(lowerMantleDeltaHigh, lowerMantleDeltaLow, diffusionIncrement.upperAndLowerDoubleSingle.z);
        }
        if (diffusionIncrement.upperAndLowerDoubleSingle.w != 0.0) {
            addDoubleSingleFastMathSafe(lowerMantleDeltaHigh, lowerMantleDeltaLow, diffusionIncrement.upperAndLowerDoubleSingle.w);
        }
        if (diffusionIncrement.broadDoubleSingleAndReserved.x != 0.0) {
            addDoubleSingleFastMathSafe(
                broadUpperMantleDeltaHigh, broadUpperMantleDeltaLow, diffusionIncrement.broadDoubleSingleAndReserved.x
            );
        }
        if (diffusionIncrement.broadDoubleSingleAndReserved.y != 0.0) {
            addDoubleSingleFastMathSafe(
                broadUpperMantleDeltaHigh, broadUpperMantleDeltaLow, diffusionIncrement.broadDoubleSingleAndReserved.y
            );
        }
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
        float accumulatedUpperFluxHigh = 0.0;
        float accumulatedUpperFluxLow = 0.0;
        float accumulatedLowerFluxHigh = 0.0;
        float accumulatedLowerFluxLow = 0.0;
        float accumulatedBroadFluxHigh = 0.0;
        float accumulatedBroadFluxLow = 0.0;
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

            const float upperFlux = computePassiveMantleEdgeDiffusiveFluxGpu(
                uniforms.interiorPlumeParameters.w, firstUpper, secondUpper,
                edge.edgeLengthMeters, edge.centerDistanceMeters
            );
            const float lowerFlux = computePassiveMantleEdgeDiffusiveFluxGpu(
                uniforms.interiorTwoLayerParameters.z, firstLower, secondLower,
                edge.edgeLengthMeters, edge.centerDistanceMeters
            );
            const float broadFlux = computePassiveMantleEdgeDiffusiveFluxGpu(
                uniforms.interiorTwoLayerParameters.w, broadDifference, 0.0,
                edge.edgeLengthMeters, edge.centerDistanceMeters
            );
            const float edgeSign = edgeSigns[slotIndex];
            addDoubleSingleFastMathSafe(accumulatedUpperFluxHigh, accumulatedUpperFluxLow, -edgeSign * upperFlux);
            addDoubleSingleFastMathSafe(accumulatedLowerFluxHigh, accumulatedLowerFluxLow, -edgeSign * lowerFlux);
            addDoubleSingleFastMathSafe(accumulatedBroadFluxHigh, accumulatedBroadFluxLow, -edgeSign * broadFlux);
        }
        const float timeOverArea = uniforms.jumpDeltaSeconds * topology.directionAndInverseArea.w;
        const float upperLateralHigh = accumulatedUpperFluxHigh * timeOverArea;
        const float upperLateralLow = accumulatedUpperFluxLow * timeOverArea;
        const float lowerLateralHigh = accumulatedLowerFluxHigh * timeOverArea;
        const float lowerLateralLow = accumulatedLowerFluxLow * timeOverArea;
        const float broadLateralHigh = accumulatedBroadFluxHigh * timeOverArea;
        const float broadLateralLow = accumulatedBroadFluxLow * timeOverArea;
        if (upperLateralHigh != 0.0) {
            addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, upperLateralHigh);
        }
        if (upperLateralLow != 0.0) {
            addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, upperLateralLow);
        }
        if (lowerLateralHigh != 0.0) {
            addDoubleSingleFastMathSafe(lowerMantleDeltaHigh, lowerMantleDeltaLow, lowerLateralHigh);
        }
        if (lowerLateralLow != 0.0) {
            addDoubleSingleFastMathSafe(lowerMantleDeltaHigh, lowerMantleDeltaLow, lowerLateralLow);
        }
        if (broadLateralHigh != 0.0) {
            addDoubleSingleFastMathSafe(broadUpperMantleDeltaHigh, broadUpperMantleDeltaLow, broadLateralHigh);
        }
        if (broadLateralLow != 0.0) {
            addDoubleSingleFastMathSafe(broadUpperMantleDeltaHigh, broadUpperMantleDeltaLow, broadLateralLow);
        }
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
        uniforms.surfaceInteriorAnchorState.z,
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
        uniforms.interiorDifferentiationRateParameters,
        uniforms.interiorIsostasyParameters,
        uniforms.interiorIsostasyBoundsParameters,
        uniforms.surfaceInteriorAnchorState.z,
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
        uniforms.crustAgeDurationWords.xyz,
        crustAndLithosphereState,
        crustAgeWords,
        densityViscosityAndTopography,
        massConservationState,
        meltDepletionAndReplenishmentState,
        replenishedMeltDepletionState,
        updatedBedrockElevation,
        updatedMaterialIndex
    );

    const float outgoingFlux = hasFluidColumn && applyRadiativeCooling
        ? computeOutgoingRadiativeFluxWattsPerSquareMeter(
              materialTable[updatedMaterialIndex].opticalSurfaceAndEmission.w,
              updatedTemperature,
              spaceTemperature
          )
        : 0.0;
    const float instantaneousEnthalpyRate = hasFluidColumn
        ? (meanAbsorbedSolarFlux + basalGeothermalFlux - outgoingFlux) *
            material.heatCapacityAndConductivity.y / fluidDepthMeters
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
    planetMantleLayerStatesOutput[cellIndex] = outputMantleLayer;
}
