#pragma once

#include "crustal-surface/fn/ThinShellTriangleGeometry.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "spherical-multigrid/schema/TangentBlockMultigridOperator.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Cached unit-sphere Voronoi adjacency CSR and canonical per-cell incident triangle stencils
// for race-free, bitwise-deterministic parallel thin-shell FEM assembly.
struct ThinShellMeshTopology {
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t cellCount = 0U;
    std::vector<std::size_t> rowOffsets;
    std::vector<std::uint32_t> neighborCells;
    std::vector<std::uint8_t> cellIncidentTriangleCounts;
    std::vector<std::array<std::uint32_t, 6>> cellIncidentTriangles;
    // Local triangle vertex index (0..2) matching cellIndex for each incident triangle slot.
    std::vector<std::array<std::uint8_t, 6>> cellIncidentLocalVertices;
    // Precomputed CSR offDiagonalBlocks slot indices for the other two vertices (in cyclic order (v+1)%3, (v+2)%3).
    std::vector<std::array<std::array<std::uint32_t, 2>, 6>> cellIncidentOffDiagonalSlots;
    std::vector<FlatChordTriangleFrame> triangleFrames;
};

// Per-cell continuum physical parameters interpolated onto the L_surface crustal grid.
struct ThinShellCellInputs {
    std::vector<double> basalDragCoefficientsPascalSecondsPerMeter;
    std::vector<double> basalMantleVelocityEastMetersPerSecond;
    std::vector<double> basalMantleVelocityNorthMetersPerSecond;
    std::vector<double> lithosphereThicknessMeters;
    std::vector<double> intactCreepViscosityPascalSeconds;
    std::vector<double> intactYieldStressPascals;
    std::vector<double> asthenosphereViscosityPascalSeconds;
    std::vector<double> fluidMobilityFactors;
    std::vector<double> crustalThicknessMeters;
    std::vector<double> crustalDensityKilogramsPerCubicMeter;
    std::vector<double> upperMantleDensityKilogramsPerCubicMeter;
    std::vector<double> negativeBuoyancyMassPerSquareMeter;
    std::vector<double> thermalLithospherePotentialNewtonsPerMeter;
    std::vector<double> subductedSlabNegativeBuoyancyKilogramsPerSquareMeter;
    std::vector<double> subductedSlabPullDirectionEast;
    std::vector<double> subductedSlabPullDirectionNorth;
    std::vector<double> surfaceElevationMeters;
    std::vector<double> surfaceGravityMetersPerSecondSquared;
    std::vector<double> midLithosphereTemperatureKelvin;
    double freeSurfaceStabilizationDurationSeconds = 0.0;
};

struct ThinShellAssembledSystem {
    std::shared_ptr<const ThinShellMeshTopology> topology;
    std::vector<sphericalMultigrid::Block2x2> diagonalBlocks;
    std::vector<sphericalMultigrid::Block2x2> offDiagonalBlocks;
    std::vector<double> rightHandSideNewtons;
    std::vector<double> triangleEffectiveViscositiesPascalSeconds;
    std::vector<double> triangleStrainRateInvariantsPerSecond;
    std::vector<double> trianglePlasticYieldFractions;
    std::vector<double> triangleDamageYieldActivities;
    // Picard-invariant per-triangle rheology and geometry caches populated on Picard iteration 0.
    std::vector<double> triangleAsthenosphereViscositiesPascalSeconds;
    std::vector<double> triangleCreepViscositiesPascalSeconds;
    std::vector<double> triangleEffectiveYieldStressesPascals;
    std::vector<double> triangleIntactCreepViscositiesPascalSeconds;
    std::vector<double> triangleIntactYieldStressesPascals;
    std::vector<double> triangleStiffnessFactors;
    std::vector<double> triangleStabilizationScales;
    std::vector<double> triangleSolidCoherences;
    std::vector<double> triangleThicknessMeters;

    [[nodiscard]] sphericalMultigrid::TangentBlockMatrixView matrixView() const noexcept {
        return sphericalMultigrid::TangentBlockMatrixView{
            .cellCount = topology ? topology->cellCount : 0U,
            .diagonalBlocks = diagonalBlocks,
            .rowOffsets = topology->rowOffsets,
            .neighborCells = topology->neighborCells,
            .offDiagonalBlocks = offDiagonalBlocks,
        };
    }
};

[[nodiscard]] std::shared_ptr<const ThinShellMeshTopology> acquireThinShellMeshTopology(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid);

// Evaluates exact flat-chord Delaunay P1 FEM triangle strain rates (exact zero strain on all rigid-body
// spherical rotations) and visco-plastic effective viscosities, and optionally computes per-cell invariants.
void evaluateThinShellTriangleRheology(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                       double planetRadiusMeters, const ThinShellCellInputs& inputs,
                                       std::span<const float> plasticDamage,
                                       std::span<const double> velocityEastNorthInterleaved,
                                       const CrustalSurfaceConfiguration& configuration,
                                       ThinShellAssembledSystem& systemOut, core::WorkQueue* workQueue = nullptr,
                                       bool reuseCachedStaticRheology = false);

// Assembles the strictly symmetric SPD 2x2-block thin viscous sheet operator (England & McKenzie 1982)
// and RHS forces (basal mantle traction + topographic GPE gradient + data-driven negative-buoyancy slab pull)
// with zero atomics and bitwise identity across thread counts.
void assembleThinShellPlateSystem(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
                                  const ThinShellCellInputs& inputs, const CrustalSurfaceConfiguration& configuration,
                                  bool assembleRightHandSide, ThinShellAssembledSystem& systemOut,
                                  core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
