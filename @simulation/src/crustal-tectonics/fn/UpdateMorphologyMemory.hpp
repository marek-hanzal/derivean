#pragma once

#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::crustalTectonics {

// Initializes working morphology memory from the prior committed memory (or empty state at Year 0).
[[nodiscard]] PlanetaryMorphologyMemory initializeWorkingMorphologyMemory(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const PlanetaryMorphologyMemory* priorMorphologyMemory,
    std::uint64_t nextRevision);

// Updates persistent per-column plastic strain, orogenic uplift, rift subsidence, and per-Voronoi-edge
// cumulative Anderson fault offsets from actual lithospheric deformation and basal mantle velocity gradients.
void updateCrustalMorphologyMemory(PlanetaryMorphologyMemory& morphologyMemory,
                                   const world::voronoiSphere::VoronoiSphereGrid& grid,
                                   const LithosphericStressField& stressField,
                                   std::span<const double> columnHeightChangeMeters, double durationSeconds,
                                   const CrustalTectonicsConfiguration& configuration) noexcept;

// Updates persistent per-column volcanic volume, locked world-space vent coordinate, and conductive vent cooling
// (including post-transfer cooling when magma supply ends early inside a subdivided geological step).
void updateVolcanicColumnMorphology(ColumnMorphologyState& columnMemory, const core::Vector3Double& columnDirectionUnit,
                                    double surfaceAreaSquareMeters, double ambientSurfaceTemperatureKelvin,
                                    double surfaceFluidMobilityFactor, double eruptedVolumeCubicMeters,
                                    double eruptedMagmaTemperatureKelvin, double durationSeconds,
                                    double remainingCoolingDurationSeconds = 0.0) noexcept;

} // namespace derivean::simulation::crustalTectonics
