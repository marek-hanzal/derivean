#pragma once

#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"

uint selectDominantPlanetSurfaceMaterialIndex(float3 weights, uint3 materialIndices) {
    // Match the committed planet inspector's categorical selection, including ties on triangle edges.
    const float greatestWeight = max(weights.x, max(weights.y, weights.z));
    uint selectedMaterialIndex = weights.x == greatestWeight ? materialIndices.x : 127u;
    if (weights.y == greatestWeight) {
        selectedMaterialIndex = min(selectedMaterialIndex, materialIndices.y);
    }
    if (weights.z == greatestWeight) {
        selectedMaterialIndex = min(selectedMaterialIndex, materialIndices.z);
    }
    return selectedMaterialIndex;
}

uint resolvePlanetSurfaceMaterialIndex(
    uint selectedMaterialIndex,
    uint thermodynamicMaterialIndex,
    uint equilibriumMaterialIndex,
    bool isRheologicallyLocked,
    StructuredBuffer<GpuMaterialParameters> materialTable
) {
    const uint selectedBaseIndex = selectedMaterialIndex & 63u;
    if (selectedBaseIndex == (thermodynamicMaterialIndex & 63u) ||
        thermodynamicMaterialIndex == kWaterMaterialIndex) {
        return equilibriumMaterialIndex;
    }
    if (thermodynamicMaterialIndex < 64u) {
        return selectedMaterialIndex;
    }
    if (isRheologicallyLocked) {
        uint liquidMaterialIndex = 0u;
        uint solidMaterialIndex = equilibriumMaterialIndex;
        resolvePhaseOpticalMaterialIndices(
            thermodynamicMaterialIndex, selectedBaseIndex, materialTable, liquidMaterialIndex, solidMaterialIndex
        );
        return solidMaterialIndex;
    }
    return resolveThermodynamicMaterialIndex(selectedBaseIndex, materialTable) >= 64u
        ? selectedBaseIndex | 64u
        : equilibriumMaterialIndex;
}
