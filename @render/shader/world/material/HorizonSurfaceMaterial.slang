#pragma once

uint resolveSurfaceFragmentMaterial(
    VertexOutput input, bool isSurfaceHorizonPass, out float surfaceTemperatureKelvin
) {
    uint materialIndex = min(uint(input.materialTableIndex + 0.5), 127u);
    surfaceTemperatureKelvin = input.temperatureKelvinOrHorizonColumnEnthalpy;
    if (isSurfaceHorizonPass) {
        const uint thermoMaterialIndex = resolveThermodynamicMaterialIndex(materialIndex, materialTable);
        const GpuMaterialParameters thermoMaterial = materialTable[thermoMaterialIndex];
        const float4 horizonWeightsAndDepth = input.orbitalOpticsOrHorizonWeightsAndDepth;
        // The weights sum to the common radial scale. Apply the horizon's 1 micrometer
        // depth guard in that scale so it covers the same physical depth at every LOD.
        const float horizonWeightSum = dot(horizonWeightsAndDepth.xyz, float3(1.0));
        const float supportedDepth = max(horizonWeightsAndDepth.w, 1.0e-6 * horizonWeightSum);
        const float specificEnthalpy = input.temperatureKelvinOrHorizonColumnEnthalpy / supportedDepth;
        const float minimumEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
        const float maximumEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(thermoMaterial);
        const float clampedEnthalpy = clamp(specificEnthalpy, minimumEnthalpy, maximumEnthalpy);
        float solidFraction = 0.0;
        bool isLocked = false;
        uint equilibriumMaterialIndex = 0u;
        equilibratePhaseFromEnthalpy(
            clampedEnthalpy,
            thermoMaterial,
            thermoMaterialIndex,
            surfaceTemperatureKelvin,
            solidFraction,
            equilibriumMaterialIndex,
            isLocked
        );
        const uint selectedMaterialIndex = selectDominantPlanetSurfaceMaterialIndex(
            horizonWeightsAndDepth.xyz,
            unpackHorizonMaterialIndices(input.packedHorizonMaterialIndicesOrSurfaceFaceSlot)
        );
        materialIndex = resolvePlanetSurfaceMaterialIndex(
            selectedMaterialIndex, thermoMaterialIndex, equilibriumMaterialIndex, isLocked, materialTable
        );
    }
    return materialIndex;
}
