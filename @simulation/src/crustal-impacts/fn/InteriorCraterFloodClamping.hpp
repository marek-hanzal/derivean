#pragma once

#include "crustal-impacts/schema/FloodedCraterFinalizationRequest.hpp"
#include "crustal-impacts/schema/GardenedRegolithEvaluation.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/ImpactCraterSample.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/InteriorCraterFloodConstraint.hpp"
#include "crustal-impacts/schema/PreparedObliqueCraterGeometry.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

void appendActiveInteriorFloodConstraint(const InteriorCraterFloodConstraint& floodConstraint,
                                         std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraintsInOut,
                                         std::uint32_t& inlineFloodCountInOut,
                                         std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraintsInOut,
                                         double& referenceFloodBurialMetersInOut);

// Applies a single flooded basin's commutative interior free-surface constraint onto running pre-flood clamp outputs.
void applySingleInteriorFloodConstraint(const InteriorCraterFloodConstraint& constraint,
                                        double preFloodElevationDeltaMeters, double& clampedElevationDeltaMetersInOut,
                                        double& exposureMaskInOut, double& slopeMultiplierInOut) noexcept;

// Evaluates exact commutative interior flood-surface clamping of pre-flood elevation delta across ALL overlapping
// flooded macro crater bowls (inline stack storage for <= 8 basins + overflow vector for 9+).
void applyActiveInteriorFloodConstraints(const std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraints,
                                         std::uint32_t inlineFloodCount,
                                         const std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraints,
                                         double preFloodElevationDeltaMeters, double& clampedElevationDeltaMetersOut,
                                         double& exposureMaskOut, double& slopeMultiplierOut) noexcept;

void mergeFloodedPreFloodAndPostFloodSamples(const ImpactCraterSample& preFloodMesoscaleSample,
                                             double preFloodWeightedEjectaDepthNumerator,
                                             const GardenedRegolithEvaluation& totalRegolith,
                                             const GardenedRegolithEvaluation& postFloodRegolith,
                                             double clampedPreFloodElevationDeltaMeters, double preFloodExposureMask,
                                             double preFloodSlopeMultiplier, ImpactCraterSample& sampleInOut,
                                             double& weightedEjectaDepthNumeratorInOut) noexcept;

void accumulateUnfloodedGardenedRegolith(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                         const ImpactCraterCatalog& catalog,
                                         const ImpactCraterSpatialIndex& spatialIndex,
                                         const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex,
                                         const std::array<std::uint32_t, 3U>* preLocatedVertices,
                                         const std::array<double, 3U>* preLocatedWeights, bool elevationOnly,
                                         ImpactCraterSample& sampleInOut) noexcept;

// Shared split-cohort prepared crater accumulation used by both per-vertex and region-hoisted evaluation paths.
void accumulateSplitCohortPreparedCrater(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double burialFillMeters,
    double floodSplitReferenceBurialMeters, const core::Vector3Double& unitDirection, double planetRadiusMeters,
    double gravityMetersPerSecondSquared, ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    ImpactCraterSample* preFloodSampleOut, double* preFloodWeightedEjectaDepthNumeratorOut, bool computeTangentSlopes,
    bool elevationOnly, double contributionWeight = 1.0) noexcept;

void finalizeFloodedCraterSample(const FloodedCraterFinalizationRequest& request, ImpactCraterSample& sampleInOut,
                                 double& weightedEjectaDepthNumeratorInOut) noexcept;

} // namespace derivean::simulation::crustalImpacts
