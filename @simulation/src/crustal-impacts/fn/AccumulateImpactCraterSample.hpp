#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/ImpactCraterSample.hpp"
#include "crustal-impacts/schema/InteriorCraterFloodConstraint.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

[[nodiscard]] double readSimpleCraterRimFraction() noexcept;

// Greedy steepest-ascent Voronoi walk starting from hintCellIndex to exact nearest Voronoi cell of unitDirection.
[[nodiscard]] std::uint32_t locateNearestVoronoiCellFromHint(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                             const core::Vector3Double& unitDirection,
                                                             std::uint32_t hintCellIndex) noexcept;

// Evaluates a prepared oblique/grazing crater at any unit direction on the sphere via exact geodesic logarithmic map.
[[nodiscard]] CraterProfileEvaluation evaluatePreparedObliqueCraterAtDirection(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry,
    const core::Vector3Double& queryDirection, double planetRadiusMeters, double* radialDistanceMetersOut = nullptr,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    bool includeAftermathMorphology = true, double positiveEjectaVolumeScale = 1.0, bool computeTangentSlopes = true,
    bool elevationOnly = false) noexcept;

void mergeCraterProfileIntoSample(const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry,
                                  const core::Vector3Double& queryDirection, const CraterProfileEvaluation& profile,
                                  double contributionWeight, ImpactCraterSample& sampleInOut,
                                  double& weightedEjectaDepthNumeratorInOut,
                                  double maximumChannelWeight = -1.0) noexcept;

void accumulatePreparedCraterContribution(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry,
    const core::Vector3Double& queryDirection, double planetRadiusMeters, ImpactCraterSample& sampleInOut,
    double& weightedEjectaDepthNumeratorInOut,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    InteriorCraterFloodConstraint* interiorFloodConstraintOut = nullptr, bool computeTangentSlopes = true,
    bool elevationOnly = false, double contributionWeight = 1.0) noexcept;

void accumulateSingleCraterContribution(
    const ImpactCraterRecord& crater, const core::Vector3Double& queryDirection, double planetRadiusMeters,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    InteriorCraterFloodConstraint* interiorFloodConstraintOut = nullptr, bool computeTangentSlopes = true,
    bool elevationOnly = false) noexcept;

[[nodiscard]] ImpactCraterRecord synthesizeMesoscaleCraterRecord(
    const core::Vector3Double& centerDirection, double diameterMeters, double gravityMetersPerSecondSquared,
    double burialFillMeters, double degradationFraction, std::uint32_t ownerCellIndex,
    double impactAngleRadians = obliqueEjectaThresholdRadians, double impactAzimuthRadians = 0.0,
    std::uint64_t morphologySeed = 0U) noexcept;

} // namespace derivean::simulation::crustalImpacts
