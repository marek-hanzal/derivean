#pragma once

// The seven float4 blocks mirror GpuPlanetCellState.hpp.
struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget; // x = cumulativeRadiated high, y = outgoingLongwaveFlux, z = incomingShortwave, w = cumulativeSolar high
    float4 doubleSingleLow; // x = depth*theta low, y = cumulativeRadiated low, z = cumulativeSolar low, w = thermoMaterialIndex
    float4 interiorThermalState; // x = mantleDeltaT high, y = mantleDeltaT low, z = crustThicknessMeters, w = basalGeothermalFlux
    float4 interiorEnergyLedger; // x = cumRadiogenic high, y = low, z = cumGeothermal high, w = low
};
