// Cohesive resolution-independent subduction trench hinge-shear and bending-moment load kernel (266 lines): applies
// Watts (2001) / McNutt & Menard (1982) Gaussian shear + zero-net-force seaward dipole with grazing-stencil variance
// floor and cross-strike multi-row parallel trench deduplication.
#include "column-flexure/fn/TrenchFlexuralLoad.hpp"

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/TrenchFlexuralLoadInternal.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnFlexure {
namespace {

// Counts parallel active trench columns stacked cross-strike within 2 rings behind/ahead of `trenchCell` (same slab
// direction, small along-strike offset) so multi-row convergent zones never over-stack 2x-3x vertical shear force
// while single-row 1-cell-wide trenches remain strictly untouched (multiplicity == 1.0).
[[nodiscard]] double computeCrossStrikeTrenchMultiplicity(
    const planetColumns::PlanetColumns& columns, const world::voronoiSphere::VoronoiSphereGrid& grid,
    const planetColumns::CompactColumnGridGeometry& compactGeometry, std::uint32_t trenchCell,
    double horizontalSlabForcePerMeter, double cellWidthMeters, double planetRadiusMeters,
    const core::Vector3Double& seawardDirection) noexcept {
    if (!(horizontalSlabForcePerMeter > 1.0) || !(cellWidthMeters > 0.0)) {
        return 1.0;
    }
    const core::Vector3Double trenchDirection = grid.cellDirections[trenchCell];
    const core::Vector3Double slabPullUnitDirection = core::scaleVector(seawardDirection, -1.0);
    const core::Vector3Double alongStrikeDirection = core::computeCrossProduct(trenchDirection, slabPullUnitDirection);
    const double alongStrikeLength = core::computeVectorLength(alongStrikeDirection);
    if (!(alongStrikeLength > 1.0e-6)) {
        return 1.0;
    }
    const core::Vector3Double alongStrikeUnit = core::scaleVector(alongStrikeDirection, 1.0 / alongStrikeLength);

    // Collect unique 1-ring and 2-ring incident neighbors without heap allocations (<= 37 cells on spherical Voronoi).
    std::array<std::uint32_t, 48U> visitedCells{};
    std::size_t visitedCount = 0U;
    visitedCells[visitedCount++] = trenchCell;
    const auto addUniqueCell = [&](std::uint32_t candidateCell) noexcept {
        for (std::size_t existingIndex = 0U; existingIndex < visitedCount; ++existingIndex) {
            if (visitedCells[existingIndex] == candidateCell) {
                return;
            }
        }
        if (visitedCount < visitedCells.size()) {
            visitedCells[visitedCount++] = candidateCell;
        }
    };

    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
    const std::uint8_t firstRingCount = grid.cellPolygonVertexCounts[trenchCell];
    const std::size_t trenchBaseSlot = static_cast<std::size_t>(trenchCell) * 6U;
    for (std::uint8_t slot = 0U; slot < firstRingCount; ++slot) {
        addUniqueCell(incidentNeighbors[trenchBaseSlot + slot]);
    }
    const std::size_t firstRingEnd = visitedCount;
    for (std::size_t ringIndex = 1U; ringIndex < firstRingEnd; ++ringIndex) {
        const std::uint32_t ringCell = visitedCells[ringIndex];
        const std::uint8_t secondRingCount = grid.cellPolygonVertexCounts[ringCell];
        const std::size_t ringBaseSlot = static_cast<std::size_t>(ringCell) * 6U;
        for (std::uint8_t slot = 0U; slot < secondRingCount; ++slot) {
            addUniqueCell(incidentNeighbors[ringBaseSlot + slot]);
        }
    }

    const double lowerStrikeOffsetMeters = trenchMultiRowStrikeWindowLowerCellFraction * cellWidthMeters;
    const double upperStrikeOffsetMeters = trenchMultiRowStrikeWindowUpperCellFraction * cellWidthMeters;
    const double maximumCrossStrikeMeters = trenchMultiRowMaximumCrossStrikeCellMultiple * cellWidthMeters;

    double multiplicity = 1.0;
    for (std::size_t visitedIndex = 1U; visitedIndex < visitedCount; ++visitedIndex) {
        const std::uint32_t neighborCell = visitedCells[visitedIndex];
        const double neighborForce = columns.slabPullForceNewtonsPerMeter[neighborCell];
        if (!(neighborForce > 1.0)) {
            continue;
        }
        const double neighborEast = columns.slabPullDirectionEast[neighborCell];
        const double neighborNorth = columns.slabPullDirectionNorth[neighborCell];
        const double neighborLengthSquared = neighborEast * neighborEast + neighborNorth * neighborNorth;
        if (!(neighborLengthSquared > 1.0e-6)) {
            continue;
        }
        const double inverseNeighborLength = 1.0 / std::sqrt(neighborLengthSquared);
        const core::Vector3Double neighborSlabDirection = core::addVectors(
            core::scaleVector(grid.cellEastTangents[neighborCell], neighborEast * inverseNeighborLength),
            core::scaleVector(grid.cellNorthTangents[neighborCell], neighborNorth * inverseNeighborLength));
        if (core::computeDotProduct(slabPullUnitDirection, neighborSlabDirection) <=
            trenchMultiRowDirectionAlignmentThreshold) {
            continue;
        }

        const core::Vector3Double chordVector =
            core::subtractVectors(grid.cellDirections[neighborCell], trenchDirection);
        const double tangentOffsetScale = planetRadiusMeters;
        const double crossStrikeOffsetMeters =
            std::abs(core::computeDotProduct(chordVector, slabPullUnitDirection)) * tangentOffsetScale;
        const double alongStrikeOffsetMeters =
            std::abs(core::computeDotProduct(chordVector, alongStrikeUnit)) * tangentOffsetScale;
        if (!(crossStrikeOffsetMeters > lowerStrikeOffsetMeters) ||
            crossStrikeOffsetMeters > maximumCrossStrikeMeters) {
            continue;
        }
        const double strikeOverlapWeight =
            1.0 - math::evaluateSmoothStep(lowerStrikeOffsetMeters, upperStrikeOffsetMeters, alongStrikeOffsetMeters);
        if (strikeOverlapWeight > 0.0) {
            multiplicity += strikeOverlapWeight * std::min(1.0, neighborForce / horizontalSlabForcePerMeter);
        }
    }
    return multiplicity;
}

} // namespace

void accumulateResolutionIndependentTrenchLoad(const planetColumns::PlanetColumns& columns,
                                               const world::voronoiSphere::VoronoiSphereGrid& grid,
                                               const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                               std::uint32_t trenchCell, double trenchElasticThicknessMeters,
                                               double gravityMetersPerSecondSquared, double planetRadiusMeters,
                                               TrenchFlexuralLoadWorkspace& workspace,
                                               std::span<double> trenchDownwardForceNewtons) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || trenchCell >= cellCount || trenchDownwardForceNewtons.size() != cellCount) {
        return;
    }

    const double horizontalSlabForcePerMeter = columns.slabPullForceNewtonsPerMeter[trenchCell];
    const double trenchArea = std::max(grid.cellAreasSquareMeters[trenchCell], 1.0);
    const double cellWidthMeters = std::sqrt(trenchArea);
    const double trenchWaterDepthMeters = std::max(0.0, columns.waterMassKilograms[trenchCell]) /
                                          (trenchArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);

    const double directionEast = columns.slabPullDirectionEast[trenchCell];
    const double directionNorth = columns.slabPullDirectionNorth[trenchCell];
    const double directionLengthSquared = directionEast * directionEast + directionNorth * directionNorth;
    const bool hasSeawardDirection = directionLengthSquared > 1.0e-6;
    core::Vector3Double seawardDirection{};
    if (hasSeawardDirection) {
        const double inverseLength = 1.0 / std::sqrt(directionLengthSquared);
        seawardDirection =
            core::addVectors(core::scaleVector(grid.cellEastTangents[trenchCell], -directionEast * inverseLength),
                             core::scaleVector(grid.cellNorthTangents[trenchCell], -directionNorth * inverseLength));
    }

    const double crossStrikeMultiplicity =
        hasSeawardDirection ? computeCrossStrikeTrenchMultiplicity(columns, grid, compactGeometry, trenchCell,
                                                                   horizontalSlabForcePerMeter, cellWidthMeters,
                                                                   planetRadiusMeters, seawardDirection)
                            : 1.0;
    const double verticalLineForce =
        (trenchVerticalToHorizontalSlabForceRatio * horizontalSlabForcePerMeter) / crossStrikeMultiplicity;
    const double totalShearForceNewtons = verticalLineForce * cellWidthMeters;

    const double intactRigidity = computeIntactFlexuralRigidityNewtonMeters(trenchElasticThicknessMeters);
    const double intactFlexuralParameter =
        computeFlexuralParameterMeters(intactRigidity, gravityMetersPerSecondSquared, trenchWaterDepthMeters);
    if (!(intactFlexuralParameter > 1000.0)) {
        trenchDownwardForceNewtons[trenchCell] += totalShearForceNewtons;
        return;
    }

    const double* incidentCenterDistances = compactGeometry.cellIncidentCenterDistancesMeters.data();
    const std::uint8_t trenchNeighborCount = grid.cellPolygonVertexCounts[trenchCell];
    const std::size_t trenchBaseSlot = static_cast<std::size_t>(trenchCell) * 6U;
    double localMaximumEdgeDistanceMeters = cellWidthMeters;
    for (std::uint8_t slot = 0U; slot < trenchNeighborCount; ++slot) {
        localMaximumEdgeDistanceMeters =
            std::max(localMaximumEdgeDistanceMeters, incidentCenterDistances[trenchBaseSlot + slot]);
    }

    const double physicalSigmaMeters = trenchShearSupportFlexuralLengthFraction * intactFlexuralParameter;
    const double sigmaMomentMeters =
        std::max(physicalSigmaMeters, trenchMomentMinimumCellSpacingFraction * localMaximumEdgeDistanceMeters);
    const double supportRadiusMeters =
        std::max(trenchSupportGaussianCutoffSigmas * physicalSigmaMeters,
                 trenchSupportMinimumCellSpacingMultiple * localMaximumEdgeDistanceMeters);

    detail::gatherTrenchStencilAndDistributeShear(columns, grid, compactGeometry, trenchCell, trenchArea,
                                                  physicalSigmaMeters, supportRadiusMeters, planetRadiusMeters,
                                                  hasSeawardDirection, seawardDirection, totalShearForceNewtons,
                                                  workspace, trenchDownwardForceNewtons);

    const std::size_t entryCount = workspace.stencilEntries.size();
    if (!hasSeawardDirection || entryCount < 2U) {
        return;
    }

    // Cap trench bending moment at the full elastic-plastic collapse moment M_p = 0.25 * sigma_y,trench * T_e^2
    // (Goetze & Evans 1979; McNutt & Menard 1982; Turcotte & Schubert 2014 Ch. 3).
    const double rawBendingMomentNewtons =
        verticalLineForce * trenchBendingMomentFlexuralLengthFraction * intactFlexuralParameter;
    const double plasticCollapseMomentNewtons =
        (0.25 * trenchPlasticBendingYieldStressPascals * trenchElasticThicknessMeters * trenchElasticThicknessMeters) /
        crossStrikeMultiplicity;
    const double bendingMomentNewtons = std::min(rawBendingMomentNewtons, plasticCollapseMomentNewtons);
    if (!(bendingMomentNewtons > 0.0)) {
        return;
    }

    workspace.stencilMomentWeights.resize(entryCount);
    const double inverseTwoMomentSigmaSquared = 0.5 / (sigmaMomentMeters * sigmaMomentMeters);
    double momentWeightSum = 0.0;
    double unweightedSeawardMomentWeightSum = 0.0;
    double gatedSeawardMomentWeightSum = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const TrenchStencilCell& entry = workspace.stencilEntries[entryIndex];
        const double rawGaussianAreaWeight =
            entry.cellAreaSquareMeters * std::exp(-entry.geodesicDistanceSquaredMeters * inverseTwoMomentSigmaSquared);
        const double gatedMomentWeight = rawGaussianAreaWeight * entry.oceanicGate;
        workspace.stencilMomentWeights[entryIndex] = gatedMomentWeight;
        momentWeightSum += gatedMomentWeight;
        if (entry.cellIndex != trenchCell) {
            unweightedSeawardMomentWeightSum += rawGaussianAreaWeight;
            gatedSeawardMomentWeightSum += gatedMomentWeight;
        }
    }

    const double meanSeawardOceanicGate =
        unweightedSeawardMomentWeightSum > 0.0 ? (gatedSeawardMomentWeightSum / unweightedSeawardMomentWeightSum) : 0.0;
    const double effectiveBendingMomentNewtons = bendingMomentNewtons * meanSeawardOceanicGate;
    if (!(effectiveBendingMomentNewtons > 0.0) || !(momentWeightSum > 0.0)) {
        return;
    }

    const double inverseMomentWeightSum = 1.0 / momentWeightSum;
    double meanSeawardDistanceMeters = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        meanSeawardDistanceMeters += (workspace.stencilMomentWeights[entryIndex] * inverseMomentWeightSum) *
                                     workspace.stencilEntries[entryIndex].seawardDistanceMeters;
    }
    double seawardDistanceVarianceSquareMeters = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const double offsetMeters =
            workspace.stencilEntries[entryIndex].seawardDistanceMeters - meanSeawardDistanceMeters;
        seawardDistanceVarianceSquareMeters +=
            (workspace.stencilMomentWeights[entryIndex] * inverseMomentWeightSum) * offsetMeters * offsetMeters;
    }
    if (!(seawardDistanceVarianceSquareMeters > 0.0)) {
        return;
    }

    // Floor seaward variance at (0.25 * sigma_M)^2 so grazing/nearly-collinear boundary stencils cannot divide by tiny
    // variance and emit 500x dipole force spikes while keeping exact zero net force and exact first moment on all
    // well-posed oceanic stencils.
    const double minimumSafeVarianceSquareMeters =
        trenchMomentMinimumVarianceSigmaSquaredFraction * sigmaMomentMeters * sigmaMomentMeters;
    const double effectiveVarianceSquareMeters =
        std::max(seawardDistanceVarianceSquareMeters, minimumSafeVarianceSquareMeters);
    const double totalMomentNewtonMeters = effectiveBendingMomentNewtons * cellWidthMeters;
    const double inverseVariancePerSquareMeter = 1.0 / effectiveVarianceSquareMeters;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const TrenchStencilCell& entry = workspace.stencilEntries[entryIndex];
        const double normalizedMomentWeight = workspace.stencilMomentWeights[entryIndex] * inverseMomentWeightSum;
        const double dipoleWeightPerMeter = normalizedMomentWeight *
                                            (entry.seawardDistanceMeters - meanSeawardDistanceMeters) *
                                            inverseVariancePerSquareMeter;
        trenchDownwardForceNewtons[entry.cellIndex] -= totalMomentNewtonMeters * dipoleWeightPerMeter;
    }
}

} // namespace derivean::simulation::columnFlexure
