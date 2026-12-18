#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

struct BoundWaterSeedSummary {
    double totalSeededWaterMassKilograms = 0.0;
    std::uint32_t hydratedCellCount = 0U;
};

// Ensures per-layer bound-water vectors on CrustalSurfaceState are sized to cellCount (zero-filled on dry planets).
void ensureLayerBoundWaterStorageInitialized(CrustalSurfaceState& stateInOut, std::uint32_t cellCount);

// Returns true when all crustal layers (lowerCrust..surfaceCap) carry sized per-layer bound-water storage.
[[nodiscard]] bool hasInitializedLayerBoundWaterStorage(const CrustalSurfaceState& state,
                                                        std::uint32_t cellCount) noexcept;

// Reads bound H2O mass per unit surface area [kg H2O / m^2] hosted strictly in the specified stratigraphic layer.
[[nodiscard]] double readCellLayerBoundWaterMassPerSquareMeter(const CrustalSurfaceState& state,
                                                               std::uint32_t layerIndex,
                                                               std::uint32_t cellIndex) noexcept;

// Sums bound H2O mass per unit surface area [kg H2O / m^2] across all crustal layers (lowerCrust..surfaceCap).
[[nodiscard]] double computeCellTotalBoundWaterMassPerSquareMeter(const CrustalSurfaceState& state,
                                                                  std::uint32_t cellIndex) noexcept;

// Explicitly initializes conserved per-layer bound H2O mass per unit surface area [kg H2O / m^2] on hydrated
// oceanic/mafic crust layers at a target bulk weight percent (Schmidt & Poli 1998; Hirschmann 2006). Keeps default
// dry planets at exact 0.0F unless invoked explicitly; when fallbackOceanicThicknessMeters > 0, cells with no
// pre-existing crust receive lower-crust water scaled to that reference oceanic column thickness.
[[nodiscard]] BoundWaterSeedSummary seedHydratedOceanicCrustBoundWater(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    double targetWaterWeightPercent, CrustalSurfaceState& stateInOut, double fallbackOceanicThicknessMeters = 0.0,
    bool hydrateBuoyantCrustCells = false);

// Conservatively mirrors the 2D crustal bound-water inventory onto the outermost 3D shell (K-1) of MaterialFields
// as waterComponent = 8U using Sinkhorn area-preserving weights and recovers matching EOS states, enabling closed
// 3D K-1 -> K-2 hydrous subduction recycling in coupled planetary runs without creating or destroying H2O mass.
[[nodiscard]] std::expected<double, std::string> synchronizeSurfaceBoundWaterToThreeDimensionalShell(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const CrustalSurfaceState& crustalSurface,
    std::span<const thermodynamics::ComponentLaw> laws, world::MaterialFields& fieldsInOut,
    std::vector<thermodynamics::ThermodynamicState>& statesInOut, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
