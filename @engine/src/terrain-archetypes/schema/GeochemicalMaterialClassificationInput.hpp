#pragma once

#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Pure physical and geochemical context driving deterministic classification into the 28-row surface material table
// (zero named geological entities, zero hardcoded per-material conditionals).
struct GeochemicalMaterialClassificationInput {
    double maficSilicateShare = 0.0;
    double felsicSilicateShare = 0.0;
    double coarseClasticShare = 0.0;
    double fineClasticShare = 0.0;
    double carbonateShare = 0.0;
    double biogenicCarbonateShare = 0.0;
    double evaporiteShare = 0.0;
    double surfaceIronShare = 0.0;
    double organicCarbonKilogramsPerSquareMeter = 0.0;
    double waterDepthMeters = 0.0;
    double poreMoistureFraction = 0.0;
    double surfaceTemperatureKelvin = 288.15;
    double crustalThicknessMeters = 0.0;
    double tectonicStrainRatePerSecond = 0.0;
    double brittleDamageFraction = 0.0;
    double sedimentThicknessMeters = 0.0;
    double lithifiedStrataFraction = 0.0;
    double volcanicHeatFluxWattsPerSquareMeter = 0.0;
    double extrusiveEdificeThicknessMeters = 0.0;
    double budykoAridityIndex = 1.0;
    double runoffDischargeCubicMetersPerSecond = 0.0;
    double localSlopeGradient = 0.0;
    double soilThicknessMeters = 0.0;
    double stratigraphicDepthMeters = 0.0;
    double porosityFraction = 0.0;
    double cementationFraction = 0.0;
    std::uint8_t baselineMatterClass = surfaceExplorer::surfaceMatterClassIgneousGranite;
    multiscaleField::MultiscaleFieldContext multiscaleField{};
};

} // namespace derivean::engine::terrainArchetypes
