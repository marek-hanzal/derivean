#pragma once

#include "simulation/material/GpuMaterialParameters.slang"

// Critical crystal packing fraction where magma locks rheologically into a solid crust (Roscoe 1952; Costa et al. 2009).
static const float kRheologicalLockupSolidFraction = 0.60;

static const uint kBasaltMaterialIndex = 6u;

static const uint kBedrockMaterialIndex = 9u;

static const uint kWaterMaterialIndex = 11u;

static const uint kIceMaterialIndex = 32u;

static const uint kSilicateMagmaMaterialIndex = 33u;

// Resolves the consistent thermodynamic parent slot so conserved enthalpy, latent heat, and column
// reference heat capacity remain invariant as a cell transitions between molten and solid phases.
uint resolveThermodynamicMaterialIndex(
    uint currentMaterialIndex,
    StructuredBuffer<GpuMaterialParameters> materialTable
) {
    const uint baseIndex = currentMaterialIndex & 63u;
    if (baseIndex == kWaterMaterialIndex || baseIndex == kIceMaterialIndex) {
        return kWaterMaterialIndex;
    }
    if (baseIndex == kSilicateMagmaMaterialIndex) {
        return kSilicateMagmaMaterialIndex | 64u;
    }
    const GpuMaterialParameters baseMaterial = materialTable[baseIndex];
    const uint baseRheology = uint(baseMaterial.rheologyParameters.x + 0.5);
    if (currentMaterialIndex >= 64u ||
        (baseRheology == 3u && baseMaterial.densityAndThermodynamics.z > 0.0 && baseMaterial.heatCapacityAndConductivity.w > 0.0)) {
        return baseIndex | 64u;
    }
    return currentMaterialIndex;
}

// Prefers an explicitly retained per-cell thermodynamic parent slot when populated (>= 0), falling back
// to inference from the visible/rheological slot for legacy or zero-initialized fixtures (#89).
uint resolveStoredThermodynamicMaterialIndex(
    float storedThermodynamicMaterialIndex,
    uint currentMaterialIndex,
    StructuredBuffer<GpuMaterialParameters> materialTable
) {
    if (storedThermodynamicMaterialIndex >= 0.0) {
        const uint storedSlot = min(uint(storedThermodynamicMaterialIndex + 0.5), 127u);
        return resolveThermodynamicMaterialIndex(storedSlot, materialTable);
    }
    return resolveThermodynamicMaterialIndex(currentMaterialIndex, materialTable);
}

// Water and ice always take their slot from the water phase equilibrium.
bool isRetainableSolidMaterialIndex(uint materialIndex, StructuredBuffer<GpuMaterialParameters> materialTable) {
    return materialIndex < 64u &&
        materialIndex != kIceMaterialIndex &&
        uint(materialTable[materialIndex].rheologyParameters.x + 0.5) == 3u;
}

// Resolves the liquid (unlocked) and solid (locked) optical material slots for phase-coupled albedo and emissivity (#83, #118).
// Preserves a valid differentiated solid rock slot (e.g. Granite or Basalt over a Peridotite thermodynamic parent) when active.
void resolvePhaseOpticalMaterialIndices(
    uint thermoMaterialIndex,
    uint currentMaterialIndex,
    StructuredBuffer<GpuMaterialParameters> materialTable,
    out uint liquidSlotOut,
    out uint solidSlotOut
) {
    const uint baseIndex = thermoMaterialIndex & 63u;
    if (baseIndex == kWaterMaterialIndex || baseIndex == kIceMaterialIndex) {
        liquidSlotOut = kWaterMaterialIndex;
        solidSlotOut = kIceMaterialIndex;
    } else {
        const bool currentIsValidSolid = isRetainableSolidMaterialIndex(currentMaterialIndex, materialTable);
        if (baseIndex == kSilicateMagmaMaterialIndex) {
            liquidSlotOut = kSilicateMagmaMaterialIndex | 64u;
            solidSlotOut = currentIsValidSolid ? currentMaterialIndex : kBasaltMaterialIndex;
        } else {
            liquidSlotOut = baseIndex | 64u;
            solidSlotOut = currentIsValidSolid ? currentMaterialIndex : baseIndex;
        }
    }
}

// Preserves differentiated solid rock lithologies (e.g. Basalt, Granite) across surface stepping,
// AMR coupling, shifts, and radiative jumps when both phases can retain rock lithology (#95, #358).
uint preserveDifferentiatedSolidMaterialIndex(
    uint previousMaterialIndex,
    float previousSolidFraction,
    uint equilibratedMaterialIndex,
    bool isEquilibratedLocked,
    StructuredBuffer<GpuMaterialParameters> materialTable
) {
    if (previousMaterialIndex != equilibratedMaterialIndex &&
        isEquilibratedLocked &&
        previousSolidFraction >= kRheologicalLockupSolidFraction &&
        isRetainableSolidMaterialIndex(previousMaterialIndex, materialTable) &&
        isRetainableSolidMaterialIndex(equilibratedMaterialIndex, materialTable)) {
        return previousMaterialIndex;
    }
    return equilibratedMaterialIndex;
}
