#pragma once

#include "surface-relief/schema/GeologicalSurfaceOpticsQuery.hpp"
#include "surface-relief/schema/GeologicalSurfaceOpticsSample.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"
#include "surface-relief/schema/SurfaceMaterialLayerStack.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer {

// Evaluates continuous USGS Spectral Library v7 geological diffuse albedo and dielectric micro-optical properties
// strictly from authoritative physical composition, tectonics, hydrology, aeolian transport, and cryosphere fields.
[[nodiscard]] GeologicalSurfaceOpticsSample evaluateGeologicalSurfaceOptics(
    const GeologicalSurfaceOpticsQuery& query) noexcept;

// Shared authoritative geological-optics overlay invoked identically by EvaluatePlanetaryCascadePoint and
// UnifiedAuthoritativeElevationSampler before solidified basalt, impact craters, and ocean/sea-ice overlays.
void applyGeologicalSurfaceOpticsOverlay(
    const SurfaceProcessReliefFields& processFields, std::span<const float> cellPlasticDamages,
    std::span<const float> cellLiquidMassFractions, const SurfaceHydrosphereReliefFields* hydrosphere,
    bool hasAuthoritativeSurfaceWater, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights, glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
    std::uint64_t planetSeed, double localElevationMeters, double macroBaseElevationMeters,
    double surfaceTemperatureKelvin, double filterWidthMeters, glm::vec3& matteAlbedoRgbInOut,
    SurfaceOpticalProperties* opticalPropertiesInOut = nullptr,
    const SurfaceProcessPointSample* preInterpolatedProcess = nullptr, double localSlopeMagnitudeOverride = -1.0,
    const MultiscaleLandformEvaluation* landformEvaluation = nullptr,
    SurfaceMaterialLayerStack* layerStackOut = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer
