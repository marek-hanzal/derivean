#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t stratigraphyChunkSize = 2048U;

template <typename Callback>
void dispatchStratigraphyRange(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && count >= 2U * stratigraphyChunkSize) {
        const std::size_t chunkCount = (count + stratigraphyChunkSize - 1U) / stratigraphyChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * stratigraphyChunkSize;
            const std::size_t end = std::min(begin + stratigraphyChunkSize, count);
            callback(begin, end);
        });
    } else {
        callback(0U, count);
    }
}

struct LayerAdvectionScratch {
    std::vector<double> cellOutflowScales;
    std::vector<float> priorThickness;
    std::vector<std::uint8_t> priorPrimary;
    std::vector<std::uint8_t> priorSecondary;
    std::vector<std::uint8_t> priorSecondaryFraction;
};

void advectLayerUpwindGather(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
                             std::span<const double> edgeNormalSpeedsMetersPerSecond, double substepDurationSeconds,
                             std::uint32_t layerIndex, CrustalSurfaceState& stateInOut, LayerAdvectionScratch& scratch,
                             core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;

    scratch.priorThickness.assign(stateInOut.layerThicknessMeters[layerIndex].begin(),
                                  stateInOut.layerThicknessMeters[layerIndex].end());
    scratch.priorPrimary.assign(stateInOut.layerPrimarySpeciesKeys[layerIndex].begin(),
                                stateInOut.layerPrimarySpeciesKeys[layerIndex].end());
    scratch.priorSecondary.assign(stateInOut.layerSecondarySpeciesKeys[layerIndex].begin(),
                                  stateInOut.layerSecondarySpeciesKeys[layerIndex].end());
    scratch.priorSecondaryFraction.assign(stateInOut.layerSecondaryFractionBytes[layerIndex].begin(),
                                          stateInOut.layerSecondaryFractionBytes[layerIndex].end());
    const auto& priorThickness = scratch.priorThickness;
    const auto& priorPrimary = scratch.priorPrimary;
    const auto& priorSecondary = scratch.priorSecondary;
    const auto& priorSecondaryFraction = scratch.priorSecondaryFraction;
    auto& cellOutflowScalesScratch = scratch.cellOutflowScales;

    cellOutflowScalesScratch.resize(cellCount);
    // Pass 1: Parallel per-cell outflow scale computation (strictly deterministic, zero scatter races).
    dispatchStratigraphyRange(cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double thickness = std::max(static_cast<double>(priorThickness[cellIndex]), 0.0);
            if (!(thickness > 0.0)) {
                cellOutflowScalesScratch[cellIndex] = 1.0;
                continue;
            }
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
            double requestedOutflow = 0.0;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
                const double outwardSpeed = edgeSign * edgeNormalSpeedsMetersPerSecond[edgeIndex];
                if (outwardSpeed > 0.0) {
                    const double edgeLength = planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
                    requestedOutflow += outwardSpeed * edgeLength * substepDurationSeconds * thickness;
                }
            }
            const double cellVolume = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex] * thickness;
            cellOutflowScalesScratch[cellIndex] = (requestedOutflow > 0.9 * cellVolume && requestedOutflow > 0.0)
                                                      ? ((0.9 * cellVolume) / requestedOutflow)
                                                      : 1.0;
        }
    });

    // Pass 2: Parallel per-cell conservative gather of outflows & inflows in fixed incident-edge order (1T == 4T
    // bitwise).
    dispatchStratigraphyRange(cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            if (!(cellArea > 0.0)) {
                continue;
            }
            const double priorCellThickness = std::max(static_cast<double>(priorThickness[cellIndex]), 0.0);
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
            double outflowVolume = 0.0;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
                const double outwardSpeed = edgeSign * edgeNormalSpeedsMetersPerSecond[edgeIndex];
                if (outwardSpeed > 0.0 && priorCellThickness > 0.0) {
                    const double edgeLength = planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
                    outflowVolume += cellOutflowScalesScratch[cellIndex] * outwardSpeed * edgeLength *
                                     substepDurationSeconds * priorCellThickness;
                }
            }
            double runningThickness = std::max(0.0, priorCellThickness - outflowVolume / cellArea);
            stateInOut.layerThicknessMeters[layerIndex][cellIndex] = static_cast<float>(runningThickness);
            stateInOut.layerPrimarySpeciesKeys[layerIndex][cellIndex] = priorPrimary[cellIndex];
            stateInOut.layerSecondarySpeciesKeys[layerIndex][cellIndex] = priorSecondary[cellIndex];
            stateInOut.layerSecondaryFractionBytes[layerIndex][cellIndex] = priorSecondaryFraction[cellIndex];

            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
                const double outwardSpeed = edgeSign * edgeNormalSpeedsMetersPerSecond[edgeIndex];
                if (!(outwardSpeed < 0.0)) {
                    continue;
                }
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t donorCell =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const double donorThickness = std::max(static_cast<double>(priorThickness[donorCell]), 0.0);
                if (!(donorThickness > 0.0)) {
                    continue;
                }
                const double edgeLength = planetRadiusMeters * edge.edgeArcRadians;
                const double incomingVolume = cellOutflowScalesScratch[donorCell] * (-outwardSpeed) * edgeLength *
                                              substepDurationSeconds * donorThickness;
                const double incomingThickness = incomingVolume / cellArea;
                if (incomingThickness > 0.0) {
                    mixLayerComposition(stateInOut, layerIndex, static_cast<std::uint32_t>(cellIndex), runningThickness,
                                        incomingThickness, priorPrimary[donorCell], priorSecondary[donorCell],
                                        static_cast<double>(priorSecondaryFraction[donorCell]) / 255.0);
                    runningThickness =
                        std::max(static_cast<double>(stateInOut.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
                }
            }
        }
    });
}

} // namespace

StratigraphicPetrologySummary evolveCrustalStratigraphy(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                        const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                                                        const SpeciesPropertyLookup& lookup,
                                                        const StratigraphyEvolutionInputs& inputs,
                                                        double durationSeconds,
                                                        const CrustalSurfaceConfiguration& configuration,
                                                        CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue) {
    (void)depositNewlyDifferentiatedColumnCrust(surfaceGrid, mapping, inputs, stateInOut);

    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t edgeCount = surfaceGrid.edges.size();
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    std::vector<double> edgeNormalSpeeds(edgeCount, 0.0);

    dispatchStratigraphyRange(edgeCount, workQueue, [&](std::size_t beginEdge, std::size_t endEdge) noexcept {
        for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
            const auto& edge = surfaceGrid.edges[edgeIndex];
            const std::uint32_t first = edge.firstCellIndex;
            const std::uint32_t second = edge.secondCellIndex;
            const core::Vector3Double velocityFirst =
                core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[first],
                                                   stateInOut.plateVelocityEastMetersPerSecond[first]),
                                 core::scaleVector(surfaceGrid.cellNorthTangents[first],
                                                   stateInOut.plateVelocityNorthMetersPerSecond[first]));
            const core::Vector3Double velocitySecond =
                core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[second],
                                                   stateInOut.plateVelocityEastMetersPerSecond[second]),
                                 core::scaleVector(surfaceGrid.cellNorthTangents[second],
                                                   stateInOut.plateVelocityNorthMetersPerSecond[second]));
            edgeNormalSpeeds[edgeIndex] =
                0.5 * (core::computeDotProduct(velocityFirst, edge.outwardTangentFromFirst) -
                       core::computeDotProduct(velocitySecond, edge.outwardTangentFromSecond));
        }
    });

    std::vector<double> cellOutflowCourant(cellCount, 0.0);
    dispatchStratigraphyRange(cellCount, workQueue, [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            if (!(cellArea > 0.0)) {
                continue;
            }
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
            double outflowRate = 0.0;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
                const double outwardSpeed = edgeSign * edgeNormalSpeeds[edgeIndex];
                if (outwardSpeed > 0.0) {
                    outflowRate += outwardSpeed * planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
                }
            }
            cellOutflowCourant[cellIndex] = (outflowRate * durationSeconds) / cellArea;
        }
    });

    double maximumCourant = 0.0;
    for (double courant : cellOutflowCourant) {
        maximumCourant = std::max(maximumCourant, courant);
    }

    if (maximumCourant > 0.0 && durationSeconds > 0.0) {
        const double targetCourant = std::max(configuration.maximumAdvectionCourantNumber, 0.05);
        const std::uint32_t substepCount = static_cast<std::uint32_t>(
            std::clamp(std::ceil(maximumCourant / targetCourant), 1.0,
                       static_cast<double>(std::max<std::uint32_t>(configuration.maximumAdvectionSubsteps, 1U))));
        const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);
        LayerAdvectionScratch advectionScratch{};

        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
             ++layerIndex) {
            const bool layerHasMatter =
                std::ranges::any_of(stateInOut.layerThicknessMeters[layerIndex], [](float thickness) noexcept {
                    return thickness > 0.0F;
                });
            if (!layerHasMatter) {
                continue;
            }
            for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
                advectLayerUpwindGather(surfaceGrid, planetRadiusMeters, edgeNormalSpeeds, substepDurationSeconds,
                                        layerIndex, stateInOut, advectionScratch, workQueue);
            }
        }
    }

    const StratigraphicPetrologySummary petrologySummary =
        applyStratigraphicMetamorphismAndAnatexis(surfaceGrid, lookup, inputs, durationSeconds, stateInOut, workQueue);
    refreshCrustalAiryElevations(surfaceGrid, lookup, inputs.upperMantleDensityKilogramsPerCubicMeter,
                                 inputs.dynamicTopographyMeters, stateInOut, workQueue);
    return petrologySummary;
}

} // namespace derivean::simulation::crustalSurface
