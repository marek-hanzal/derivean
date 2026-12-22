#include "column-flexure/fn/TrenchFlexuralLoadInternal.hpp"

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::columnFlexure::detail {

void gatherTrenchStencilAndDistributeShear(const planetColumns::PlanetColumns& columns,
                                           const world::voronoiSphere::VoronoiSphereGrid& grid,
                                           const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                           std::uint32_t trenchCell, double trenchArea, double physicalSigmaMeters,
                                           double supportRadiusMeters, double planetRadiusMeters,
                                           bool hasSeawardDirection, const core::Vector3Double& seawardDirection,
                                           double totalShearForceNewtons, TrenchFlexuralLoadWorkspace& workspace,
                                           std::span<double> trenchDownwardForceNewtons) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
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
}

} // namespace derivean::simulation::columnFlexure::detail
