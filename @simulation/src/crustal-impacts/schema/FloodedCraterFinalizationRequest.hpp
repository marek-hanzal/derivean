#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSample.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/InteriorCraterFloodConstraint.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

struct FloodedCraterFinalizationRequest {
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid;
    const ImpactCraterCatalog& catalog;
    const ImpactCraterSpatialIndex& spatialIndex;
    const core::Vector3Double& unitDirection;
    std::uint32_t nearestCellIndex = 0U;
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr;
    const std::array<double, 3U>* preLocatedWeights = nullptr;
    bool includeGardenedRegolith = false;
    const std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraints;
    std::uint32_t inlineFloodCount = 0U;
    const std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraints;
    double referenceFloodBurialMeters = 0.0;
    const ImpactCraterSample& preFloodMesoscaleSample;
    double preFloodWeightedEjectaDepthNumerator = 0.0;
    bool elevationOnly = false;
};

} // namespace derivean::simulation::crustalImpacts
