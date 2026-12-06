#include "simulation/PhaseEquilibriumCommon.slang"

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
    float4 radiativeBudget; // x = cumulativeRadiated high, y = outgoingLongwaveFlux, z = incomingShortwave, w = reserved
    float4 doubleSingleLow; // x = depth*theta low, y = cumulativeRadiated low, zw = reserved
};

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
    float reservedPadding0;
    float reservedPadding1;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CellUpdateUniforms> uniforms : register(b0, space2);
StructuredBuffer<PlanetCellTopology> planetTopologies : register(t0, space0);
StructuredBuffer<PlanetEdgeGeometry> planetEdges : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStatesInput : register(t2, space0);
StructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes : register(t3, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t4, space0);
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput : register(u0, space1);
#else
ConstantBuffer<CellUpdateUniforms> uniforms;
StructuredBuffer<PlanetCellTopology> planetTopologies;
StructuredBuffer<PlanetEdgeGeometry> planetEdges;
StructuredBuffer<PlanetCellState> planetCellStatesInput;
StructuredBuffer<PlanetEdgeFlux> planetEdgeFluxes;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<PlanetCellState> planetCellStatesOutput;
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
    const uint thermoMaterialIndex = resolveThermodynamicMaterialIndex(currentMaterialIndex, materialTable);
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

    const float updatedDepth = max(1.0e-3, currentState.depthAndMomentum.x + stepSeconds * depthRate);
    float conservedEnthalpyHigh = currentState.thermalAndRates.x;
    float conservedEnthalpyLow = currentState.doubleSingleLow.x;
    addDoubleSingleFastMathSafe(conservedEnthalpyHigh, conservedEnthalpyLow, stepSeconds * enthalpyRate);

    const float rawAdvectedSpecificEnthalpy = (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth;
    const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
    const float clampedAdvectedSpecificEnthalpy = clamp(
        rawAdvectedSpecificEnthalpy,
        minimumSpecificEnthalpy,
        maximumSpecificEnthalpy
    );
    if (clampedAdvectedSpecificEnthalpy != rawAdvectedSpecificEnthalpy) {
        conservedEnthalpyHigh = updatedDepth * clampedAdvectedSpecificEnthalpy;
        conservedEnthalpyLow = 0.0;
    }

    // Slice 1 + 2 + #76: 3-regime Stefan-Boltzmann radiative enthalpy cooling with 48-bit fast-math-safe
    // double-single accounting so both immediate cooling and lifetime E_thermal + E_radiated == E_0 stay exact.
    float cumulativeRadiatedHigh = currentState.radiativeBudget.x;
    float cumulativeRadiatedLow = currentState.doubleSingleLow.y;
    const float spaceTemperature = max(uniforms.spaceBackgroundTemperatureKelvin, 0.1);

    if (uniforms.radiativeCoolingEnabledFlag > 0.5) {
        const float specificEnthalpyDrop = computeRadiativeEnthalpyDropKelvin(
            clampedAdvectedSpecificEnthalpy,
            material,
            updatedDepth,
            spaceTemperature,
            stepSeconds
        );
        const float minimumEnthalpy = updatedDepth * spaceTemperature;
        applyDoubleSingleRadiativeCooling(
            conservedEnthalpyHigh,
            conservedEnthalpyLow,
            cumulativeRadiatedHigh,
            cumulativeRadiatedLow,
            minimumEnthalpy,
            updatedDepth * specificEnthalpyDrop
        );
    }

    // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
    const float updatedSpecificEnthalpy = clamp(
        (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth,
        spaceTemperature,
        maximumSpecificEnthalpy
    );
    float updatedTemperature = updatedSpecificEnthalpy;
    float updatedSolidFraction = 0.0;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = false;
    equilibratePhaseFromEnthalpy(
        updatedSpecificEnthalpy,
        material,
        currentMaterialIndex,
        updatedTemperature,
        updatedSolidFraction,
        updatedMaterialIndex,
        isRheologicallyLocked
    );

    const float outgoingLongwaveFlux = (uniforms.radiativeCoolingEnabledFlag > 0.5)
        ? computeOutgoingRadiativeFluxWattsPerSquareMeter(
              material.opticalSurfaceAndEmission.w,
              updatedTemperature,
              spaceTemperature
          )
        : 0.0;
    const float temperatureRate = (updatedTemperature - currentState.thermalAndRates.y) / max(stepSeconds, 1.0e-5);

    float3 updatedMomentum = float3(0.0, 0.0, 0.0);
    if (!isRheologicallyLocked) {
        updatedMomentum = currentState.depthAndMomentum.yzw + stepSeconds * accumulatedMomentumFlux * inverseArea;
        const float3 unitNormal = topology.directionAndInverseArea.xyz;
        updatedMomentum -= unitNormal * dot(updatedMomentum, unitNormal);

        const float viscosity = evaluateSuspensionViscosityPascalSeconds(material, updatedTemperature, updatedSolidFraction);
        const float kinematicViscosity = viscosity * material.densityAndThermodynamics.y;
        const float inverseDepth = 1.0 / updatedDepth;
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

    PlanetCellState outputState;
    outputState.depthAndMomentum = float4(updatedDepth, updatedMomentum);
    outputState.thermalAndRates = float4(conservedEnthalpyHigh, updatedTemperature, depthRate, temperatureRate);
    outputState.substrateAndMaterial = float4(
        currentState.substrateAndMaterial.x,
        updatedSolidFraction,
        float(updatedMaterialIndex),
        currentState.substrateAndMaterial.w
    );
    outputState.radiativeBudget = float4(
        cumulativeRadiatedHigh,
        outgoingLongwaveFlux,
        currentState.radiativeBudget.z,
        0.0
    );
    outputState.doubleSingleLow = float4(
        conservedEnthalpyLow,
        cumulativeRadiatedLow,
        0.0,
        0.0
    );
    planetCellStatesOutput[cellIndex] = outputState;
}
