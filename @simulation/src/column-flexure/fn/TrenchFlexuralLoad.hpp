// Cohesive resolution-independent subduction trench flexural load owner (284 lines): distributes one active trench
// column's vertical shear load V_0 * L_strike and plastic-collapse-capped seaward bending moment M_0 * L_strike over a
// deterministic multi-ring geodesic Gaussian neighborhood on the trench and subducting oceanic plate, guaranteeing
// exact shear-force conservation (sum w_k = 1), exact zero net dipole force (sum d_k = 0), exact unit first moment
// (sum d_k * s_k = 1), pole/antipode safety, and plastic collapse moment saturation M_p = 0.25 * sigma_y,trench * T_e^2
// across all Voronoi sphere resolutions.
#pragma once

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-tectonics/fn/CompactTectonicsGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::columnFlexure {

struct TrenchStencilCell {
    std::uint32_t cellIndex = 0U;
    double seawardDistanceMeters = 0.0;
    double geodesicDistanceSquaredMeters = 0.0;
    double cellAreaSquareMeters = 0.0;
    double oceanicGate = 1.0;
};

struct TrenchFlexuralLoadWorkspace {
    std::vector<std::uint32_t> stencilVisitStamp;
    std::uint32_t currentStencilVisitStamp = 0U;
    std::vector<std::uint32_t> stencilQueue;
    std::vector<TrenchStencilCell> stencilEntries;
    std::vector<double> stencilShearWeights;
    std::vector<double> stencilMomentWeights;

    void resize(std::uint32_t cellCount) {
        if (stencilVisitStamp.size() != cellCount) {
            stencilVisitStamp.assign(cellCount, 0U);
            currentStencilVisitStamp = 0U;
        }
    }
};

// Distributes one active subduction trench column's vertical shear load V_0 * L_strike and plastic-collapse-capped
// seaward bending moment M_0 * L_strike over a deterministic resolution-independent flexural neighborhood on the
// trench and subducting oceanic plate. Guarantees exact shear-force conservation (sum w_k = 1), exact zero net force
// of the moment dipole (sum d_k = 0), and exact first moment (sum d_k * s_k = 1) across all Voronoi resolutions.
inline void accumulateResolutionIndependentTrenchLoad(const planetColumns::PlanetColumns& columns,
                                                      const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                      const columnTectonics::CompactTectonicsGeometry& compactGeometry,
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

    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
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
    const double halfSupportAngleRadians =
        std::min(0.5 * std::numbers::pi, 0.5 * supportRadiusMeters / std::max(planetRadiusMeters, 1.0));
    const double maximumChordLength = 2.0 * std::sin(halfSupportAngleRadians);
    const double maximumChordLengthSquared = maximumChordLength * maximumChordLength;

    workspace.resize(cellCount);
    ++workspace.currentStencilVisitStamp;
    if (workspace.currentStencilVisitStamp == 0U) {
        std::fill(workspace.stencilVisitStamp.begin(), workspace.stencilVisitStamp.end(), 0U);
        workspace.currentStencilVisitStamp = 1U;
    }
    const std::uint32_t activeVisitStamp = workspace.currentStencilVisitStamp;

    workspace.stencilQueue.clear();
    workspace.stencilEntries.clear();
    workspace.stencilVisitStamp[trenchCell] = activeVisitStamp;
    workspace.stencilQueue.push_back(trenchCell);

    const core::Vector3Double& trenchDirection = grid.cellDirections[trenchCell];
    for (std::size_t queueCursor = 0U; queueCursor < workspace.stencilQueue.size(); ++queueCursor) {
        const std::uint32_t currentCell = workspace.stencilQueue[queueCursor];
        if (currentCell == trenchCell) {
            workspace.stencilEntries.push_back(TrenchStencilCell{
                .cellIndex = trenchCell,
                .seawardDistanceMeters = 0.0,
                .geodesicDistanceSquaredMeters = 0.0,
                .cellAreaSquareMeters = trenchArea,
                .oceanicGate = 1.0,
            });
        } else {
            const core::Vector3Double& candidateDirection = grid.cellDirections[currentCell];
            const core::Vector3Double chordVector = core::subtractVectors(candidateDirection, trenchDirection);
            const double chordLengthSquared = std::max(0.0, core::computeDotProduct(chordVector, chordVector));
            const double chordLength = std::sqrt(chordLengthSquared);
            const double halfAngleSine = std::min(1.0, 0.5 * chordLength);
            const double geodesicDistanceMeters = planetRadiusMeters * (2.0 * std::asin(halfAngleSine));
            if (geodesicDistanceMeters <= supportRadiusMeters + 1.0) {
                const double continentalRatio =
                    columns.felsicThicknessMeters[currentCell] / trenchOuterRiseContinentalSuppressionScaleMeters;
                const double oceanicGate = 1.0 / (1.0 + continentalRatio * continentalRatio);
                if (hasSeawardDirection) {
                    const double halfAngleCosine = std::sqrt(std::max(0.0, 1.0 - halfAngleSine * halfAngleSine));
                    const double fullAngleSine = 2.0 * halfAngleSine * halfAngleCosine;
                    const double seawardDistanceMeters =
                        fullAngleSine > 1.0e-12
                            ? (geodesicDistanceMeters *
                               (core::computeDotProduct(candidateDirection, seawardDirection) / fullAngleSine))
                            : 0.0;
                    if (seawardDistanceMeters > 1.0e-3) {
                        workspace.stencilEntries.push_back(TrenchStencilCell{
                            .cellIndex = currentCell,
                            .seawardDistanceMeters = seawardDistanceMeters,
                            .geodesicDistanceSquaredMeters = geodesicDistanceMeters * geodesicDistanceMeters,
                            .cellAreaSquareMeters = std::max(grid.cellAreasSquareMeters[currentCell], 1.0),
                            .oceanicGate = oceanicGate,
                        });
                    }
                } else {
                    workspace.stencilEntries.push_back(TrenchStencilCell{
                        .cellIndex = currentCell,
                        .seawardDistanceMeters = 0.0,
                        .geodesicDistanceSquaredMeters = geodesicDistanceMeters * geodesicDistanceMeters,
                        .cellAreaSquareMeters = std::max(grid.cellAreasSquareMeters[currentCell], 1.0),
                        .oceanicGate = oceanicGate,
                    });
                }
            }
        }

        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[currentCell];
        const std::size_t baseSlot = static_cast<std::size_t>(currentCell) * 6U;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborCell = incidentNeighbors[baseSlot + slot];
            if (workspace.stencilVisitStamp[neighborCell] == activeVisitStamp) {
                continue;
            }
            const core::Vector3Double neighborChord =
                core::subtractVectors(grid.cellDirections[neighborCell], trenchDirection);
            const double neighborChordSquared = core::computeDotProduct(neighborChord, neighborChord);
            if (neighborChordSquared <= maximumChordLengthSquared) {
                workspace.stencilVisitStamp[neighborCell] = activeVisitStamp;
                workspace.stencilQueue.push_back(neighborCell);
            }
        }
    }

    const std::size_t entryCount = workspace.stencilEntries.size();
    workspace.stencilShearWeights.resize(entryCount);
    const double inverseTwoShearSigmaSquared = 0.5 / (physicalSigmaMeters * physicalSigmaMeters);
    double shearWeightSum = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const TrenchStencilCell& entry = workspace.stencilEntries[entryIndex];
        const double shearWeight = entry.cellAreaSquareMeters * entry.oceanicGate *
                                   std::exp(-entry.geodesicDistanceSquaredMeters * inverseTwoShearSigmaSquared);
        workspace.stencilShearWeights[entryIndex] = shearWeight;
        shearWeightSum += shearWeight;
    }
    if (shearWeightSum > 0.0) {
        const double shearForcePerWeight = totalShearForceNewtons / shearWeightSum;
        for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
            trenchDownwardForceNewtons[workspace.stencilEntries[entryIndex].cellIndex] +=
                shearForcePerWeight * workspace.stencilShearWeights[entryIndex];
        }
    } else {
        trenchDownwardForceNewtons[trenchCell] += totalShearForceNewtons;
    }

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
