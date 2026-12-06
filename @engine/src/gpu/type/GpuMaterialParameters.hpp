#pragma once

namespace derivean::engine::gpu {

// 80-byte (5 x float4) GPU material table entry projected from @simulation MaterialCatalog.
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
    float minimumTemperatureKelvin = 2.7255f;
    float maximumTemperatureKelvin = 3400.0f;

    float linearAlbedoRed = 0.06f;
    float linearAlbedoGreen = 0.06f;
    float linearAlbedoBlue = 0.07f;
    float thermalEmissivity = 0.95f;

    float specificHeatCapacityJoulesPerKilogramKelvin = 1200.0f;
    float inverseVolumetricHeatCapacity = 1.0f / (2900.0f * 1200.0f);
    float thermalConductivityWattsPerMeterKelvin = 2.5f;
    float latentHeatOfFusionJoulesPerKilogram = 400000.0f;
};
static_assert(sizeof(GpuMaterialParameters) == 80U, "GpuMaterialParameters must be 5 x float4 (80 bytes)");

} // namespace derivean::engine::gpu
