// Cohesive ping-pong deep-time planetary radiative + solar + lateral mantle diffusion + plume heat-pipe shader (292 lines).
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
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<RadiativeJumpUniforms> uniforms : register(b0, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
StructuredBuffer<PlanetCellTopology> planetTopology : register(t1, space0);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t2, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t3, space0);
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput : register(u0, space1);
#else
ConstantBuffer<RadiativeJumpUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
StructuredBuffer<PlanetCellTopology> planetTopology;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput;
#endif

[shader("compute")]
[numthreads(64, 1, 1)]
void csMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint cellIndex = dispatchThreadIdentifier.x;
    if (cellIndex >= uniforms.elementCount) {
        return;
    }

    PlanetCellState cellState = planetCellStatesInput[cellIndex];
    if (uniforms.jumpDeltaSeconds <= 0.0) {
        planetCellStatesOutput[cellIndex] = cellState;
        return;
    }
    const uint currentMaterialIndex = min(uint(cellState.substrateAndMaterial.z + 0.5), 127u);
    const uint thermoMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(cellState.doubleSingleLow.w, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    const float fluidDepthMeters = max(cellState.depthAndMomentum.x, 1.0e-3);
    float enthalpyHigh = cellState.thermalAndRates.x;
    float enthalpyLow = cellState.doubleSingleLow.x;
    float radiatedHigh = cellState.radiativeBudget.x;
    float radiatedLow = cellState.doubleSingleLow.y;
    float solarHigh = cellState.radiativeBudget.w;
    float solarLow = cellState.doubleSingleLow.z;
    const float initialSpecificEnthalpy = (enthalpyHigh + enthalpyLow) / fluidDepthMeters;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.1);
    const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);

    const float3 unitNormal = planetTopology[cellIndex].directionAndInverseArea.xyz;
    const bool applyRadiativeCooling = (uniforms.surfaceAnchorDirection.w > 0.5);
    const float minimumEnthalpy = fluidDepthMeters * min(spaceTemperature, minimumSpecificEnthalpy);
    const float maximumEnthalpy = fluidDepthMeters * maximumSpecificEnthalpy;
    float meanAbsorbedSolarFlux = 0.0;

    if (applyRadiativeCooling) {
        uint liquidOpticalSlot = currentMaterialIndex;
        uint solidOpticalSlot = currentMaterialIndex;
        resolvePhaseOpticalMaterialIndices(thermoMaterialIndex, liquidOpticalSlot, solidOpticalSlot);
        const float liquidAlbedo = computeSurfaceSolarAlbedoGpu(materialTable[liquidOpticalSlot]);
        const float solidAlbedo = computeSurfaceSolarAlbedoGpu(materialTable[solidOpticalSlot]);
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
            fluidDepthMeters,
            incidentSolarFlux,
            liquidAlbedo,
            solidAlbedo,
            spaceTemperature,
            uniforms.jumpDeltaSeconds,
            netDeltaTheta,
            absorbedSolarTheta,
            radiatedTheta
        );
        meanAbsorbedSolarFlux =
            (material.heatCapacityAndConductivity.y > 0.0 && uniforms.jumpDeltaSeconds > 0.0)
                ? ((absorbedSolarTheta * fluidDepthMeters) / (material.heatCapacityAndConductivity.y * uniforms.jumpDeltaSeconds))
                : 0.0;

        applyDoubleSingleNetRadiativeBalance(
            enthalpyHigh,
            enthalpyLow,
            radiatedHigh,
            radiatedLow,
            solarHigh,
            solarLow,
            minimumEnthalpy,
            maximumEnthalpy,
            fluidDepthMeters * netDeltaTheta,
            fluidDepthMeters * absorbedSolarTheta
        );
    }

    // Slice 4.1 + 4.2: Race-free antisymmetric lateral mantle heat diffusion on SCVT edges +
    // mantle reservoir, 4-isotope radiogenic decay, plume heat-pipe / geothermal exchange, and crust growth.
    float mantleDeltaHigh = cellState.interiorThermalState.x;
    float mantleDeltaLow = cellState.interiorThermalState.y;
    const uint interiorFlags = uint(uniforms.interiorConvectionParameters.w + 0.5);
    const bool applyLateralDiffusion =
        ((interiorFlags & 1u) != 0u) && ((interiorFlags & 4u) != 0u) &&
        (uniforms.interiorPlumeParameters.w > 0.0 || uniforms.surfaceInteriorAnchorState.w > 0.0);
    if (applyLateralDiffusion) {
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
        float accumulatedMantleFlux = 0.0;
        for (uint slotIndex = 0u; slotIndex < incidentCount; ++slotIndex) {
            const PlanetEdgeGeometry edge = planetEdges[edgeIndices[slotIndex]];
            const PlanetCellState firstState = planetCellStatesInput[edge.firstCellIndex];
            const PlanetCellState secondState = planetCellStatesInput[edge.secondCellIndex];
            const PlanetCellTopology firstTopology = planetTopology[edge.firstCellIndex];
            const PlanetCellTopology secondTopology = planetTopology[edge.secondCellIndex];
            const float firstMantleDelta = firstState.interiorThermalState.x + firstState.interiorThermalState.y;
            const float secondMantleDelta = secondState.interiorThermalState.x + secondState.interiorThermalState.y;
            const float minIncidentArea = min(firstTopology.areaAndCounts.x, secondTopology.areaAndCounts.x);
            const float edgeFlux = computeLateralMantleEdgeHeatFluxGpu(
                uniforms.interiorPlumeParameters.w,
                uniforms.surfaceInteriorAnchorState.w,
                uniforms.interiorReservoirParameters.x,
                uniforms.surfaceInteriorAnchorState.z,
                firstMantleDelta,
                secondMantleDelta,
                firstTopology.areaAndCounts.w,
                secondTopology.areaAndCounts.w,
                edge.edgeLengthMeters,
                edge.centerDistanceMeters,
                minIncidentArea,
                uniforms.jumpDeltaSeconds
            );
            accumulatedMantleFlux -= edgeSigns[slotIndex] * edgeFlux;
        }
        const float lateralMantleDelta =
            uniforms.jumpDeltaSeconds * accumulatedMantleFlux * topology.directionAndInverseArea.w;
        if (lateralMantleDelta != 0.0) {
            addDoubleSingleFastMathSafe(mantleDeltaHigh, mantleDeltaLow, lateralMantleDelta);
        }
    }
    float crustThicknessMeters = cellState.interiorThermalState.z;
    float basalGeothermalFlux = 0.0;
    float cumulativeRadiogenicHigh = cellState.interiorEnergyLedger.x;
    float cumulativeRadiogenicLow = cellState.interiorEnergyLedger.y;
    float cumulativeGeothermalHigh = cellState.interiorEnergyLedger.z;
    float cumulativeGeothermalLow = cellState.interiorEnergyLedger.w;
    applyInteriorGeothermalExchangeGpu(
        uniforms.interiorReservoirParameters,
        uniforms.interiorCrustParameters,
        uniforms.interiorConvectionParameters,
        uniforms.interiorPlumeParameters,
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

    // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
    const float updatedSpecificEnthalpy = clamp(
        (enthalpyHigh + enthalpyLow) / fluidDepthMeters,
        min(spaceTemperature, minimumSpecificEnthalpy),
        maximumSpecificEnthalpy
    );
    float updatedTemperature = updatedSpecificEnthalpy;
    float updatedSolidFraction = 0.0;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = false;
    equilibratePhaseFromEnthalpy(
        updatedSpecificEnthalpy,
        material,
        thermoMaterialIndex,
        updatedTemperature,
        updatedSolidFraction,
        updatedMaterialIndex,
        isRheologicallyLocked
    );

    const float outgoingFlux = applyRadiativeCooling
        ? computeOutgoingRadiativeFluxWattsPerSquareMeter(
              material.opticalSurfaceAndEmission.w,
              updatedTemperature,
              spaceTemperature
          )
        : 0.0;
    const float instantaneousNetRate =
        (meanAbsorbedSolarFlux + basalGeothermalFlux - outgoingFlux) * material.heatCapacityAndConductivity.y / fluidDepthMeters;

    if (isRheologicallyLocked) {
        cellState.depthAndMomentum.yzw = float3(0.0, 0.0, 0.0);
    }
    cellState.thermalAndRates.x = enthalpyHigh;
    cellState.thermalAndRates.y = updatedTemperature;
    cellState.thermalAndRates.w = instantaneousNetRate;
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
}
