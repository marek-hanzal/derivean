// Cohesive Audusse (2004) well-balanced surface shallow-water + Coriolis + 48-bit enthalpy continuum shader with 16x16 cooperative shared-memory stencil tiling (358 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;   // x = fluidDepth, y = momentumEast, z = momentumNorth, w = temperatureKelvin
    float4 enthalpyAndRates;           // x = depth*T (high), y = dh/dt, z = dT/dt, w = solidFraction
    float4 substrateAndMaterial;       // x = bedrockElevation, y = gpuMaterialIndex, z = poreMoisture, w = cumulativeRadiatedDepthT (high)
    float4 precisionAndThermodynamics; // x = depth*T (low), y = cumulativeRadiated (low), z = thermoMaterialIndex, w = thermalColumnDepthMeters
};

struct SurfaceStepUniforms {
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainStepDeltaSeconds;
    float4 physicsParameters; // x = gravity, y = minimumTurbulentDragCoefficient, z = reserved, w = reserved
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SurfaceStepUniforms> uniforms : register(b0, space2);
StructuredBuffer<SurfaceCellState> surfaceStatesInput : register(t0, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t1, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput : register(u0, space1);
#else
ConstantBuffer<SurfaceStepUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStatesInput;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceStatesOutput;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;
static const uint kTileInteriorDimension = 16u;
static const uint kTilePaddedDimension = 18u;
static const uint kTilePaddedCellCount = kTilePaddedDimension * kTilePaddedDimension;

// Compact neighbor stencil state shared across the 16x16 workgroup (32 B/cell -> 10,368 B total),
// cutting global VRAM reads per workgroup from 1,280 x 64 B down to 324 cells (~3.95x less read traffic, #130).
groupshared float4 sharedStencilKinematicsAndEnthalpy[kTilePaddedCellCount];      // x=depth, y=momentumEast, z=momentumNorth, w=enthalpyHigh
groupshared float4 sharedStencilThermodynamicsAndBedrock[kTilePaddedCellCount];   // x=solidFraction, y=bedrock, z=enthalpyLow, w=0

struct CompactStencilCell {
    float4 kinematicsAndEnthalpy;
    float4 thermodynamicsAndBedrock;
};

uint computeCellFlatIndex(uint domainIndex, uint eastIndex, uint northIndex) {
    return domainIndex * kCellsPerDomain + northIndex * kDomainDimension + eastIndex;
}

CompactStencilCell packStencilCell(SurfaceCellState cellState) {
    CompactStencilCell packedCell;
    packedCell.kinematicsAndEnthalpy = float4(
        cellState.depthMomentumTemperature.x,
        cellState.depthMomentumTemperature.y,
        cellState.depthMomentumTemperature.z,
        cellState.enthalpyAndRates.x
    );
    packedCell.thermodynamicsAndBedrock = float4(
        cellState.enthalpyAndRates.w,
        cellState.substrateAndMaterial.x,
        cellState.precisionAndThermodynamics.x,
        0.0
    );
    return packedCell;
}

CompactStencilCell loadSharedStencilCell(uint tileIndex) {
    CompactStencilCell cell;
    cell.kinematicsAndEnthalpy = sharedStencilKinematicsAndEnthalpy[tileIndex];
    cell.thermodynamicsAndBedrock = sharedStencilThermodynamicsAndBedrock[tileIndex];
    return cell;
}

// Well-balanced reflective outer boundary ghost (LeVeque 2002, §7.3.3): zero normal mass/enthalpy flux,
// exact lake-at-rest pressure balance, and zero non-physical wraparound across opposite 32 km domain edges (#90).
CompactStencilCell makeReflectiveBoundaryGhost(CompactStencilCell interiorCell, bool interfaceAlongEast) {
    CompactStencilCell ghostCell = interiorCell;
    if (interfaceAlongEast) {
        ghostCell.kinematicsAndEnthalpy.y = -interiorCell.kinematicsAndEnthalpy.y;
    } else {
        ghostCell.kinematicsAndEnthalpy.z = -interiorCell.kinematicsAndEnthalpy.z;
    }
    return ghostCell;
}

// Well-balanced Audusse et al. (2004) hydrostatic reconstruction + LeVeque (2002) Rusanov flux.
// Calling this identically from both sides guarantees bit-exact antisymmetric mass and enthalpy exchange.
float4 computeInterfaceFlux(
    CompactStencilCell leftCell,
    CompactStencilCell rightCell,
    bool interfaceAlongEast,
    float gravity,
    out float leftPressureOut,
    out float rightPressureOut
) {
    const float halfGravity = 0.5 * gravity;
    const float leftDepth = max(leftCell.kinematicsAndEnthalpy.x, 1.0e-3);
    const float rightDepth = max(rightCell.kinematicsAndEnthalpy.x, 1.0e-3);
    const float leftMobileDepth = leftDepth * computeMobileLiquidFraction(leftCell.thermodynamicsAndBedrock.x);
    const float rightMobileDepth = rightDepth * computeMobileLiquidFraction(rightCell.thermodynamicsAndBedrock.x);
    if (leftMobileDepth <= 0.0 && rightMobileDepth <= 0.0) {
        leftPressureOut = 0.0;
        rightPressureOut = 0.0;
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    const float leftEffectiveBedrock = leftCell.thermodynamicsAndBedrock.y + (leftDepth - leftMobileDepth);
    const float rightEffectiveBedrock = rightCell.thermodynamicsAndBedrock.y + (rightDepth - rightMobileDepth);

    const float interfaceBedrock = max(leftEffectiveBedrock, rightEffectiveBedrock);
    const float leftReconstructedDepth = max(0.0, leftMobileDepth + leftEffectiveBedrock - interfaceBedrock);
    const float rightReconstructedDepth = max(0.0, rightMobileDepth + rightEffectiveBedrock - interfaceBedrock);

    const float leftVelocityNormal =
        (interfaceAlongEast ? leftCell.kinematicsAndEnthalpy.y : leftCell.kinematicsAndEnthalpy.z) / leftDepth;
    const float rightVelocityNormal =
        (interfaceAlongEast ? rightCell.kinematicsAndEnthalpy.y : rightCell.kinematicsAndEnthalpy.z) / rightDepth;
    const float leftVelocityTangent =
        (interfaceAlongEast ? leftCell.kinematicsAndEnthalpy.z : leftCell.kinematicsAndEnthalpy.y) / leftDepth;
    const float rightVelocityTangent =
        (interfaceAlongEast ? rightCell.kinematicsAndEnthalpy.z : rightCell.kinematicsAndEnthalpy.y) / rightDepth;

    const float waveSpeed = max(
        abs(leftVelocityNormal) + sqrt(gravity * leftReconstructedDepth),
        abs(rightVelocityNormal) + sqrt(gravity * rightReconstructedDepth)
    );

    const float leftFlux = leftReconstructedDepth * leftVelocityNormal;
    const float rightFlux = rightReconstructedDepth * rightVelocityNormal;
    const float depthFlux = 0.5 * (leftFlux + rightFlux) - 0.5 * waveSpeed * (rightReconstructedDepth - leftReconstructedDepth);

    const bool flowPositive = (depthFlux >= 0.0);
    const float upwindSpecificEnthalpy = flowPositive
        ? ((leftCell.kinematicsAndEnthalpy.w + leftCell.thermodynamicsAndBedrock.z) / leftDepth)
        : ((rightCell.kinematicsAndEnthalpy.w + rightCell.thermodynamicsAndBedrock.z) / rightDepth);
    const float enthalpyFlux = depthFlux * upwindSpecificEnthalpy;

    leftPressureOut = halfGravity * leftReconstructedDepth * leftReconstructedDepth;
    rightPressureOut = halfGravity * rightReconstructedDepth * rightReconstructedDepth;
    const float normalMomentumFlux =
        0.5 * (leftFlux * leftVelocityNormal + leftPressureOut + rightFlux * rightVelocityNormal + rightPressureOut) -
        0.5 * waveSpeed * (rightFlux - leftFlux);
    const float tangentMomentumFlux = depthFlux * (flowPositive ? leftVelocityTangent : rightVelocityTangent);

    return float4(depthFlux, normalMomentumFlux, tangentMomentumFlux, enthalpyFlux);
}

[shader("compute")]
[numthreads(16, 16, 1)]
void csMain(
    uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
    uint3 groupIdentifier : SV_GroupID,
    uint3 groupThreadIdentifier : SV_GroupThreadID,
    uint groupThreadIndex : SV_GroupIndex
) {
    const uint eastIndex = dispatchThreadIdentifier.x;
    const uint northIndex = dispatchThreadIdentifier.y;
    const uint domainIndex = dispatchThreadIdentifier.z;
    if (domainIndex >= 4u) {
        return;
    }

    // Cooperative zero-duplicate-read 18x18 tile load: each thread loads its own interior cell once into
    // registers (kept for outputState) and writes the 7 stencil floats to shared memory; only threads 0..67
    // load the 68 perimeter halo cells (324 total global loads vs 1,280 untiled = 3.95x less read traffic, #130).
    const uint clampedEastIndex = min(eastIndex, kDomainDimension - 1u);
    const uint clampedNorthIndex = min(northIndex, kDomainDimension - 1u);
    const uint centerIndex = computeCellFlatIndex(domainIndex, clampedEastIndex, clampedNorthIndex);
    const SurfaceCellState centerState = surfaceStatesInput[centerIndex];
    const CompactStencilCell centerStencil = packStencilCell(centerState);

    const uint localCenterEast = groupThreadIdentifier.x + 1u;
    const uint localCenterNorth = groupThreadIdentifier.y + 1u;
    const uint tileCenterIndex = localCenterNorth * kTilePaddedDimension + localCenterEast;
    sharedStencilKinematicsAndEnthalpy[tileCenterIndex] = centerStencil.kinematicsAndEnthalpy;
    sharedStencilThermodynamicsAndBedrock[tileCenterIndex] = centerStencil.thermodynamicsAndBedrock;

    if (groupThreadIndex < 68u) {
        uint haloTileEast = 0u;
        uint haloTileNorth = 0u;
        if (groupThreadIndex < 18u) {
            haloTileEast = groupThreadIndex;
            haloTileNorth = 0u;
        } else if (groupThreadIndex < 36u) {
            haloTileEast = groupThreadIndex - 18u;
            haloTileNorth = 17u;
        } else if (groupThreadIndex < 52u) {
            haloTileEast = 0u;
            haloTileNorth = (groupThreadIndex - 36u) + 1u;
        } else {
            haloTileEast = 17u;
            haloTileNorth = (groupThreadIndex - 52u) + 1u;
        }
        const int globalHaloEast = clamp(
            int(groupIdentifier.x * kTileInteriorDimension) - 1 + int(haloTileEast),
            0,
            int(kDomainDimension - 1u)
        );
        const int globalHaloNorth = clamp(
            int(groupIdentifier.y * kTileInteriorDimension) - 1 + int(haloTileNorth),
            0,
            int(kDomainDimension - 1u)
        );
        const SurfaceCellState haloLoadedState =
            surfaceStatesInput[computeCellFlatIndex(domainIndex, uint(globalHaloEast), uint(globalHaloNorth))];
        const CompactStencilCell haloPackedCell = packStencilCell(haloLoadedState);
        const uint haloTileIndex = haloTileNorth * kTilePaddedDimension + haloTileEast;
        sharedStencilKinematicsAndEnthalpy[haloTileIndex] = haloPackedCell.kinematicsAndEnthalpy;
        sharedStencilThermodynamicsAndBedrock[haloTileIndex] = haloPackedCell.thermodynamicsAndBedrock;
    }
    GroupMemoryBarrierWithGroupSync();

    if (eastIndex >= kDomainDimension || northIndex >= kDomainDimension) {
        return;
    }

    const float spacingMeters = uniforms.domainSpacingsMeters[domainIndex];
    const float referenceDepthMeters = uniforms.domainReferenceDepthsMeters[domainIndex];
    const float stepSeconds = uniforms.domainStepDeltaSeconds[domainIndex];
    const float gravity = uniforms.physicsParameters.x;
    const float inverseSpacing = 1.0 / spacingMeters;

    const uint tileEastIndex = tileCenterIndex + 1u;
    const CompactStencilCell eastNeighbor = (eastIndex + 1u < kDomainDimension)
        ? loadSharedStencilCell(tileEastIndex)
        : makeReflectiveBoundaryGhost(centerStencil, true);
    const uint tileWestIndex = tileCenterIndex - 1u;
    const CompactStencilCell westNeighbor = (eastIndex > 0u)
        ? loadSharedStencilCell(tileWestIndex)
        : makeReflectiveBoundaryGhost(centerStencil, true);
    const uint tileNorthIndex = tileCenterIndex + kTilePaddedDimension;
    const CompactStencilCell northNeighbor = (northIndex + 1u < kDomainDimension)
        ? loadSharedStencilCell(tileNorthIndex)
        : makeReflectiveBoundaryGhost(centerStencil, false);
    const uint tileSouthIndex = tileCenterIndex - kTilePaddedDimension;
    const CompactStencilCell southNeighbor = (northIndex > 0u)
        ? loadSharedStencilCell(tileSouthIndex)
        : makeReflectiveBoundaryGhost(centerStencil, false);

    const uint currentMaterialIndex = min(uint(centerState.substrateAndMaterial.y + 0.5), 127u);
    const uint thermoMaterialIndex =
        resolveStoredThermodynamicMaterialIndex(centerState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable);
    const GpuMaterialParameters material = materialTable[thermoMaterialIndex];

    float eastLeftPressure, eastRightPressure;
    float westLeftPressure, westRightPressure;
    float northLeftPressure, northRightPressure;
    float southLeftPressure, southRightPressure;
    const float4 fluxEast = computeInterfaceFlux(centerStencil, eastNeighbor, true, gravity, eastLeftPressure, eastRightPressure);
    const float4 fluxWest = computeInterfaceFlux(westNeighbor, centerStencil, true, gravity, westLeftPressure, westRightPressure);
    const float4 fluxNorth = computeInterfaceFlux(centerStencil, northNeighbor, false, gravity, northLeftPressure, northRightPressure);
    const float4 fluxSouth = computeInterfaceFlux(southNeighbor, centerStencil, false, gravity, southLeftPressure, southRightPressure);

    const float depthRate = ((fluxWest.x - fluxEast.x) + (fluxSouth.x - fluxNorth.x)) * inverseSpacing;
    const float momentumEastRate =
        (((fluxWest.y - westRightPressure) - (fluxEast.y - eastLeftPressure)) + (fluxSouth.z - fluxNorth.z)) * inverseSpacing;
    const float momentumNorthRate =
        ((fluxWest.z - fluxEast.z) + ((fluxSouth.y - southRightPressure) - (fluxNorth.y - northLeftPressure))) * inverseSpacing;
    const float enthalpyRate = ((fluxWest.w - fluxEast.w) + (fluxSouth.w - fluxNorth.w)) * inverseSpacing;

    const float minimumDepth = max(1.0e-3, referenceDepthMeters * 0.15);
    const float updatedDepth = max(minimumDepth, centerState.depthMomentumTemperature.x + stepSeconds * depthRate);
    float conservedEnthalpyHigh = centerState.enthalpyAndRates.x;
    float conservedEnthalpyLow = centerState.precisionAndThermodynamics.x;
    addDoubleSingleFastMathSafe(conservedEnthalpyHigh, conservedEnthalpyLow, stepSeconds * enthalpyRate);
    const float rawSpecificEnthalpy = (conservedEnthalpyHigh + conservedEnthalpyLow) / updatedDepth;
    const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
    const float clampedSpecificEnthalpy = clamp(
        rawSpecificEnthalpy,
        minimumSpecificEnthalpy,
        maximumSpecificEnthalpy
    );
    if (clampedSpecificEnthalpy != rawSpecificEnthalpy) {
        conservedEnthalpyHigh = updatedDepth * clampedSpecificEnthalpy;
        conservedEnthalpyLow = 0.0;
    }

    // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
    float updatedTemperature = clampedSpecificEnthalpy;
    float updatedSolidFraction = 0.0;
    uint updatedMaterialIndex = currentMaterialIndex;
    bool isRheologicallyLocked = false;
    equilibratePhaseFromEnthalpy(
        clampedSpecificEnthalpy,
        material,
        thermoMaterialIndex,
        updatedTemperature,
        updatedSolidFraction,
        updatedMaterialIndex,
        isRheologicallyLocked
    );
    updatedMaterialIndex = preserveDifferentiatedSolidMaterialIndex(
        currentMaterialIndex,
        centerState.enthalpyAndRates.w,
        updatedMaterialIndex,
        isRheologicallyLocked
    );
    const float temperatureRate = (updatedTemperature - centerState.depthMomentumTemperature.w) / max(stepSeconds, 1.0e-5);

    float updatedMomentumEast = 0.0;
    float updatedMomentumNorth = 0.0;
    if (!isRheologicallyLocked) {
        updatedMomentumEast = centerState.depthMomentumTemperature.y + stepSeconds * momentumEastRate;
        updatedMomentumNorth = centerState.depthMomentumTemperature.z + stepSeconds * momentumNorthRate;

        // Slice 3: Exact energy-conserving local f-plane Coriolis rotation (f = 2 * Omega * sin(latAnchor)).
        const float coriolisF = uniforms.physicsParameters.z;
        if (coriolisF != 0.0) {
            const float angle = coriolisF * stepSeconds;
            const float c = cos(angle);
            const float s = sin(angle);
            const float rotEast = c * updatedMomentumEast + s * updatedMomentumNorth;
            const float rotNorth = -s * updatedMomentumEast + c * updatedMomentumNorth;
            updatedMomentumEast = rotEast;
            updatedMomentumNorth = rotNorth;
        }

        const float viscosity = evaluateSuspensionViscosityPascalSeconds(material, updatedTemperature, updatedSolidFraction);
        const float kinematicViscosity = viscosity * material.densityAndThermodynamics.y;
        const float inverseDepth = 1.0 / updatedDepth;
        const float flowSpeed = sqrt(updatedMomentumEast * updatedMomentumEast + updatedMomentumNorth * updatedMomentumNorth) * inverseDepth;
        const float dragCoefficient = max(uniforms.physicsParameters.y, material.dragAndTemperatureBounds.x);
        const float molecularDrag = 3.0 * kinematicViscosity * inverseDepth * inverseDepth;
        const float turbulentDrag = dragCoefficient * flowSpeed * inverseDepth;
        const float dampingScale = 1.0 / (1.0 + stepSeconds * (molecularDrag + turbulentDrag));

        updatedMomentumEast *= dampingScale;
        updatedMomentumNorth *= dampingScale;

        // Savage & Hutter (1989) Coulomb basal friction for granular materials (sand, snow, avalanches).
        const float coulombTangent = material.dragAndTemperatureBounds.y;
        if (coulombTangent > 0.0 && flowSpeed > 0.0) {
            const float dampedSpeed = flowSpeed * dampingScale;
            const float coulombDeceleration = coulombTangent * gravity * stepSeconds;
            const float granularScale = (dampedSpeed <= coulombDeceleration) ? 0.0 : ((dampedSpeed - coulombDeceleration) / dampedSpeed);
            updatedMomentumEast *= granularScale;
            updatedMomentumNorth *= granularScale;
        }
    }

    SurfaceCellState outputState;
    outputState.depthMomentumTemperature = float4(updatedDepth, updatedMomentumEast, updatedMomentumNorth, updatedTemperature);
    outputState.enthalpyAndRates = float4(conservedEnthalpyHigh, depthRate, temperatureRate, updatedSolidFraction);
    outputState.substrateAndMaterial = float4(
        centerState.substrateAndMaterial.x,
        float(updatedMaterialIndex),
        centerState.substrateAndMaterial.z,
        centerState.substrateAndMaterial.w
    );
    outputState.precisionAndThermodynamics = float4(
        conservedEnthalpyLow,
        centerState.precisionAndThermodynamics.y,
        float(thermoMaterialIndex),
        centerState.precisionAndThermodynamics.w
    );
    surfaceStatesOutput[centerIndex] = outputState;
}
