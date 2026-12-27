#pragma once

#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Single-owner retained floating sea-ice optics and layer-stack updater shared across 2.5D/Pass-1 live surface edits
// (ApplyLiveSurfaceEditLedgers) and Scale C 3D volumetric columns (InternalVolumetricLiveOverlays).
void applyRetainedFloatingSeaIceSurfaceOptics(const glm::vec3& surfaceAlbedoRgb, float preservedSeaIceBlendWeight,
                                              float surfaceTemperatureKelvin,
                                              SurfaceOpticalProperties& opticalPropertiesInOut,
                                              SurfaceMaterialLayerStack& layerStackInOut) noexcept;

// Applies active live impact-crater and brittle-fracture ledger edits onto one evaluated surface sample.
// Preserves overlying liquid water (and regional floating-ice concentration for Pass-1 chunk cohesion) whenever the
// edited solid surface stays below the liquid water elevation, retains floating consolidated surface ice when edited
// above waterline over an underlying water column, and clears water state only when solid bedrock emerges above water.
[[nodiscard]] bool applyLiveSurfaceEditLedgersToSample(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                                       bool includeDepositedBolideVoxels,
                                                       SurfaceMaterialSample& sampleInOut, double& elevationMetersInOut,
                                                       bool includeLiveSeismicEdits = true) noexcept;

} // namespace derivean::engine::surfaceExplorer
