#pragma once

namespace derivean::engine::gpu {

// 64-byte (4 x float4) GPU material table entry projected from @simulation MaterialCatalog.
// Slots [0..63] store native-phase materials; slots [64..127] store their molten counterparts.
struct GpuMaterialParameters {
    float referenceDensityKilogramsPerCubicMeter = 2900.0f;
    float inverseReferenceDensity = 1.0f / 2900.0f;
    float solidusTemperatureKelvin = 1400.0f;
    float liquidusTemperatureKelvin = 1750.0f;

    float rheologyModelCode = 1.0f; // 0 = Newtonian, 1 = VFT melt, 2 = Granular Coulomb, 3 = Rigid solid
    float vogelFulcherAOrReferenceViscosity = -4.55f;
    float vogelFulcherConstantB = 5200.0f;
    float vogelFulcherConstantC = 580.0f;

    float basalDragCoefficient = 0.0025f;
    float coulombFrictionTangent = 0.0f;
    float minimumTemperatureKelvin = 200.0f;
    float maximumTemperatureKelvin = 3200.0f;

    float linearAlbedoRed = 0.06f;
    float linearAlbedoGreen = 0.06f;
    float linearAlbedoBlue = 0.07f;
    float thermalEmissivity = 0.95f;
};

} // namespace derivean::engine::gpu
