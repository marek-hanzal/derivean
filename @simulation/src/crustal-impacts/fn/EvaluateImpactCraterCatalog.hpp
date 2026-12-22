#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/InteriorCraterFloodClamping.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "crustal-impacts/fn/MesoscaleCraterTileSynthesis.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSample.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/InteriorCraterFloodConstraint.hpp"
#include "crustal-impacts/schema/MesoscaleBandTileMetrics.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Evaluates a single indexed macro crater using its precomputed spatial-index geometry and chord reject when present.
void accumulateIndexedMacroCrater(const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
                                  std::uint32_t craterIndex, const core::Vector3Double& unitDirection,
                                  double gravityMetersPerSecondSquared, ImpactCraterSample& sampleInOut,
                                  double& weightedEjectaDepthNumeratorInOut,
                                  InteriorCraterFloodConstraint* floodConstraintOut, bool computeTangentSlopes,
                                  bool elevationOnly) noexcept;

// Evaluates ONLY explicit planetary sub-resolution macro craters overlapping nearestCellIndex.
[[nodiscard]] ImpactCraterSample evaluateMacroImpactCratersAtDirection(
    const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
    const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex, double minimumMacroDiameterMeters = 0.0,
    bool computeTangentSlopes = true, bool elevationOnly = false) noexcept;

// Accumulates material-bound, generation-aware deterministic mesoscale crater bands [beginBandIndex, endBandIndex).
void accumulateMesoscaleImpactBandsAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, std::uint32_t beginBandIndex, std::uint32_t endBandIndex,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    double floodSplitReferenceBurialMeters = 0.0, ImpactCraterSample* preFloodSampleOut = nullptr,
    double* preFloodWeightedEjectaDepthNumeratorOut = nullptr, bool computeTangentSlopes = true,
    bool elevationOnly = false, const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr) noexcept;

void accumulateMacroCratersAndFloodConstraints(
    const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
    const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex, double gravityMetersPerSecondSquared,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraintsOut, std::uint32_t& inlineFloodCountOut,
    std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraintsOut, double& referenceFloodBurialMetersOut,
    bool computeTangentSlopes = true, bool elevationOnly = false);

[[nodiscard]] ImpactCraterSample evaluateImpactCraterBandsAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, std::uint32_t endBandIndex, bool includeGardenedRegolith,
    bool computeTangentSlopes = true, bool elevationOnly = false,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr) noexcept;

// Evaluates explicit macro craters plus Band 0 (4-30 km) mesoscale craters for far Base LOD (>64 km).
[[nodiscard]] ImpactCraterSample evaluateMacroAndBandZeroImpactCratersAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, bool computeTangentSlopes = true, bool elevationOnly = false) noexcept;

// Evaluates the COMPLETE authoritative impact crater field (explicit macro craters + all 5 material-bound mesoscale
// bands 40 m - 30 km + fluence-gated gardened regolith) with C^0 continuity across Delaunay edges, remelt boundaries,
// and cube faces, flooding older topography jointly with basin flood fills while preserving younger post-flood impacts.
[[nodiscard]] ImpactCraterSample evaluateImpactCraterCatalogAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, bool computeTangentSlopes = true, bool elevationOnly = false,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr) noexcept;

} // namespace derivean::simulation::crustalImpacts
