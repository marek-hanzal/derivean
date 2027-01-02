#pragma once

#include <cstdint>

namespace derivean::engine::surfaceInspection {

// Section 3: 28-row material classification, optics, surface state, and exposed constituent fractions.
struct SurfaceInspectionMaterial {
    std::uint8_t primaryMaterialRowIndex = 0U;
    std::uint8_t secondaryMaterialRowIndex = 0U;
    double primaryBlendWeight = 1.0;
    double secondaryBlendWeight = 0.0;
    double roughness = 0.0;
    double metallic = 0.0;
    double porosity = 0.0;
    double temperatureKelvin = 0.0;
    double annualMeanTemperatureKelvin = 0.0;
    double seasonalTemperatureOffsetKelvin = 0.0;
    double diurnalTemperatureOffsetKelvin = 0.0;
    double precipitationSolidFraction = 0.0;
    double surfaceFrostPotential = 0.0;
    bool thermalCycleActive = false;
    double pressureBar = 0.0;
    double wetness = 0.0;
    double poreMoisture = 0.0;
    double waterDepthMeters = 0.0;
    double snowIceDepthMeters = 0.0;
    double sedimentThicknessMeters = 0.0;
    double soilThicknessMeters = 0.0;
    double bedrockHardness = 0.0;
    double maficSilicateFraction = 0.0;
    double felsicSilicateFraction = 0.0;
    double clasticFraction = 0.0;
    double carbonateFraction = 0.0;
    double evaporiteFraction = 0.0;
    double surfaceIronFraction = 0.0;
    bool exposedStratigraphyAvailable = false;

    [[nodiscard]] bool operator==(const SurfaceInspectionMaterial&) const = default;
};

} // namespace derivean::engine::surfaceInspection
