#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/schema/DiagnosticSurfaceLayerData.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"

#include <cstdint>
#include <span>
#include <string>

namespace derivean::engine::surfaceExplorer {

enum class ScalarDiagnosticPalette : std::uint8_t {
    Thermal = 0,
    Mineral = 1,
    Pressure = 2,
    Liquid = 3,
    HypsometricElevation = 4,
    StrainAndDamage = 5,
    BasaltCrust = 6,
    FelsicCrust = 7,
    LithosphereThickness = 8,
    CratonicKeel = 9,
    SlabPull = 10,
    WaterDepth = 11,
    SeaIce = 12,
    Precipitation = 13,
    Aridity = 14,
    SedimentCover = 15,
    VolcanicEdifices = 16,
    GlacialErosion = 17,
    SoilThickness = 18,
    VegetationBiomass = 19,
    BiogenicCarbonate = 20,
};

[[nodiscard]] DiagnosticSurfaceLayerData buildScalarDiagnosticLayer(std::string label, std::string unit,
                                                                    std::span<const double> values,
                                                                    ScalarDiagnosticPalette palette);

[[nodiscard]] DiagnosticSurfaceLayerData buildElevationDiagnosticLayer(std::span<const double> elevationsMeters);

[[nodiscard]] DiagnosticSurfaceLayerData buildHeatFluxDiagnosticLayer(
    std::span<const double> surfaceHeatFluxWattsPerSquareMeter);

[[nodiscard]] DiagnosticSurfaceLayerData buildCrustalMotionDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildCrustalStrainDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildLowerCrustBasaltDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildUpperCrustFelsicDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildThermalLithosphereDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildPlasticDamageDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildCratonicKeelDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildSlabPullDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildMantleFlowDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildWaterDepthDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildSeaIceDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildPrecipitationDiagnosticLayer(
    const SurfaceProcessReliefFields* processFields, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildAridityDiagnosticLayer(const SurfaceProcessReliefFields* processFields,
                                                                     std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildSedimentCoverDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildVolcanicEdificesDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildGlacialErosionDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildSoilThicknessDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildVegetationBiomassDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

[[nodiscard]] DiagnosticSurfaceLayerData buildBiogenicCarbonateDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount);

} // namespace derivean::engine::surfaceExplorer
