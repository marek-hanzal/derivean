#include "column-flexure/fn/TrenchFlexuralLoad.hpp"

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/TrenchFlexuralLoadInternal.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnFlexure {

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
    const double verticalLineForce = trenchVerticalToHorizontalSlabForceRatio * horizontalSlabForcePerMeter;
    const double trenchArea = std::max(grid.cellAreasSquareMeters[trenchCell], 1.0);
    const double cellWidthMeters = std::sqrt(trenchArea);
    const double totalShearForceNewtons = verticalLineForce * cellWidthMeters;

    const double intactRigidity = computeIntactFlexuralRigidityNewtonMeters(trenchElasticThicknessMeters);
    const double intactFlexuralParameter =
        computeFlexuralParameterMeters(intactRigidity, gravityMetersPerSecondSquared);
    if (!(intactFlexuralParameter > 1000.0)) {
        trenchDownwardForceNewtons[trenchCell] += totalShearForceNewtons;
        return;
    }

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
        0.25 * trenchPlasticBendingYieldStressPascals * trenchElasticThicknessMeters * trenchElasticThicknessMeters;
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
    if (!(seawardDistanceVarianceSquareMeters > 1.0e-6 * sigmaMomentMeters * sigmaMomentMeters)) {
        return;
    }

    const double totalMomentNewtonMeters = effectiveBendingMomentNewtons * cellWidthMeters;
    const double inverseVariancePerSquareMeter = 1.0 / seawardDistanceVarianceSquareMeters;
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
