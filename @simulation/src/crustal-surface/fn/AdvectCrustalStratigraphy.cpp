// Cohesive spherical crustal stratigraphy evolution orchestrator (~745 lines): builds the substep-invariant Voronoi
// advection stencil, runs coupled substeps of Zalesak (1979) multidimensional Flux-Corrected Transport (with Shu &
// Osher 1988 3-stage SSP-RK3), strictly bounded intensive transport for plastic damage and thermal lithosphere,
// conservative parallel-transported tangent-vector advection for persistent trench slab-pull memory, timestep-invariant
// McKenzie (1978) / McKenzie & Bickle (1988) continuous ridge decompression accretion and cooling, and coordinates
// convergent subduction + offset arcs, petrology, ductile channel flow, and Airy isostasy.
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

#include "crustal-surface/fn/ColumnRecycledCrustAggregation.hpp"

#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/AdvectStratigraphyFluxCorrected.hpp"
#include "crustal-surface/fn/ApplyContinuousRidgeDecompression.hpp"
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/BuildAdvectionStencil.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

void computeCellDonorOutflowScaleAndArea(const PrecomputedAdvectionStencil& stencil, std::size_t cellIndex,
                                         double& outflowScaleOut, double& scaledOutflowAreaOut) noexcept {
    const std::uint8_t outgoingCount = stencil.outgoingCounts[cellIndex];
    if (outgoingCount == 0U) {
        outflowScaleOut = 1.0;
        scaledOutflowAreaOut = 0.0;
        return;
    }
    const std::uint32_t* outgoing = stencil.outgoingEdges.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
    double requestedOutflowArea = 0.0;
    for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
        requestedOutflowArea += stencil.edgeSafeFlowAreaSquareMeters[outgoing[slot]];
    }
    const double cellArea = stencil.cellAreaSquareMeters[cellIndex];
    const double outflowScale =
        (requestedOutflowArea > cellArea && requestedOutflowArea > 0.0) ? (cellArea / requestedOutflowArea) : 1.0;
    outflowScaleOut = outflowScale;
    scaledOutflowAreaOut = outflowScale * requestedOutflowArea;
}

void populateDonorOutflowScales(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                LayerAdvectionScratch& scratch, core::WorkQueue* workQueue) {
    scratch.donorOutflowScales.resize(cellCount);
    scratch.scaledOutflowVolumesCubicMeters.resize(cellCount);
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                computeCellDonorOutflowScaleAndArea(stencil, cellIndex, scratch.donorOutflowScales[cellIndex],
                                                    scratch.scaledOutflowVolumesCubicMeters[cellIndex]);
            }
        });
}

// Strictly bounded 2nd-order TVD MUSCL-Hancock intensive material transport for inherited scalar fields
// (plasticDamage and oceanic thermal lithosphere thickness). Pure mechanical divergence without magmatic asthenosphere
// upwelling preserves material properties until explicit continuous ridge decompression resets newly opened seafloor
// area (Bercovici & Ricard 2014; Parsons & Sclater 1977; Stein & Stein 1992; Van Leer 1979).
void advectIntensiveScalarSlopeLimitedGather(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                             std::size_t edgeCount, std::vector<float>& scalarFieldInOut,
                                             double minimumValue, double maximumValue, LayerAdvectionScratch& scratch,
                                             core::WorkQueue* workQueue) {
    std::vector<float> priorValues = scalarFieldInOut;
    scratch.gradientEastPerMeter.resize(cellCount);
    scratch.gradientNorthPerMeter.resize(cellCount);
    scratch.stageEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.donorOutflowScales.resize(cellCount);
    scratch.scaledOutflowVolumesCubicMeters.resize(cellCount);

    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellValue =
                    std::clamp(static_cast<double>(priorValues[cellIndex]), minimumValue, maximumValue);
                const std::uint8_t neighborCount = stencil.gradientNeighborCounts[cellIndex];
                const GradientNeighborTerm* terms =
                    stencil.gradientNeighborTerms.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                double gradientEast = 0.0;
                double gradientNorth = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double neighborValue = std::clamp(
                        static_cast<double>(priorValues[terms[slot].neighborCellIndex]), minimumValue, maximumValue);
                    const double difference = neighborValue - cellValue;
                    gradientEast += terms[slot].weightEastPerMeter * difference;
                    gradientNorth += terms[slot].weightNorthPerMeter * difference;
                }
                scratch.gradientEastPerMeter[cellIndex] = gradientEast;
                scratch.gradientNorthPerMeter[cellIndex] = gradientNorth;
            }
        });

    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double flowArea = stencil.edgeSafeFlowAreaSquareMeters[edgeIndex];
                if (!(flowArea > 0.0)) {
                    scratch.stageEdgeVolumesCubicMeters[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t donor = stencil.edgeDonorCells[edgeIndex];
                const std::uint32_t receiver = stencil.edgeReceiverCells[edgeIndex];
                const double donorValue =
                    std::clamp(static_cast<double>(priorValues[donor]), minimumValue, maximumValue);
                const double receiverValue =
                    std::clamp(static_cast<double>(priorValues[receiver]), minimumValue, maximumValue);
                const double downwindJump = receiverValue - donorValue;
                const double centeredJump =
                    (scratch.gradientEastPerMeter[donor] * stencil.edgeDonorToReceiverEastMeters[edgeIndex]) +
                    (scratch.gradientNorthPerMeter[donor] * stencil.edgeDonorToReceiverNorthMeters[edgeIndex]);
                const double upwindJump = (2.0 * centeredJump) - downwindJump;
                double limitedHalfSlope = 0.0;
                if (upwindJump * downwindJump > 0.0) {
                    limitedHalfSlope = (upwindJump * downwindJump) / (upwindJump + downwindJump);
                }
                const double minimumPairValue = std::min(donorValue, receiverValue);
                const double maximumPairValue = std::max(donorValue, receiverValue);
                const double reconstructedValue =
                    std::clamp(donorValue + (stencil.edgeCharacteristicFactors[edgeIndex] * limitedHalfSlope),
                               minimumPairValue, maximumPairValue);
                scratch.stageEdgeVolumesCubicMeters[edgeIndex] = reconstructedValue;
            }
        });

    populateDonorOutflowScales(stencil, cellCount, scratch, workQueue);

    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellArea = stencil.cellAreaSquareMeters[cellIndex];
                if (!(cellArea > 0.0)) {
                    continue;
                }
                const double retainedArea =
                    std::max(0.0, cellArea - scratch.scaledOutflowVolumesCubicMeters[cellIndex]);
                const double cellValue =
                    std::clamp(static_cast<double>(priorValues[cellIndex]), minimumValue, maximumValue);
                double weightedValueSum = retainedArea * cellValue;
                double totalWeightArea = retainedArea;
                const std::uint8_t incomingCount = stencil.incomingCounts[cellIndex];
                const std::uint32_t* incoming =
                    stencil.incomingEdges.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t edgeIndex = incoming[slot];
                    const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                    const double incomingArea =
                        scratch.donorOutflowScales[donorCell] * stencil.edgeSafeFlowAreaSquareMeters[edgeIndex];
                    if (incomingArea > 0.0) {
                        weightedValueSum += incomingArea * scratch.stageEdgeVolumesCubicMeters[edgeIndex];
                        totalWeightArea += incomingArea;
                    }
                }
                if (totalWeightArea > 0.0) {
                    scalarFieldInOut[cellIndex] =
                        static_cast<float>(std::clamp(weightedValueSum / totalWeightArea, minimumValue, maximumValue));
                }
            }
        });
}

// Exact isometric geodesic parallel transport of tangent vector V from T_{fromDirection} S^2 to T_{toDirection} S^2:
// V_rot = V - ((V . n_to) / (1 + n_from . n_to)) * (n_from + n_to). Preserves |V| and orthogonality identically
// without east/north coordinate-frame pole distortion.
[[nodiscard]] core::Vector3Double parallelTransportTangentVectorOnSphere(
    const core::Vector3Double& tangentVector, const core::Vector3Double& fromDirection,
    const core::Vector3Double& toDirection) noexcept {
    const double onePlusDot = 1.0 + core::computeDotProduct(fromDirection, toDirection);
    if (!(onePlusDot > 1.0e-12)) {
        return core::projectOntoTangentPlane(tangentVector, toDirection);
    }
    const double scale = core::computeDotProduct(tangentVector, toDirection) / onePlusDot;
    const core::Vector3Double directionSum = core::addVectors(fromDirection, toDirection);
    return core::subtractVectors(tangentVector, core::scaleVector(directionSum, scale));
}

// Conservatively advects trench slab-pull memory (magnitude [kg/m^2] + tangent pull direction) as an intrinsic
// spherical tangent vector density across the precomputed advection stencil with exact parallel transport so slab
// pull migrates with moving trenches instead of leaving stationary ghost scars (Astra S3; bitwise 1T == NT).
void advectSlabPullMemoryTangentVectorConservative(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                   const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                                   CrustalSurfaceState& stateInOut, LayerAdvectionScratch& scratch,
                                                   core::WorkQueue* workQueue) {
    populateDonorOutflowScales(stencil, cellCount, scratch, workQueue);
    std::vector<core::Vector3Double> priorSlabVectors(cellCount, core::Vector3Double{0.0, 0.0, 0.0});

    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double magnitude = std::max(
                    static_cast<double>(stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex]),
                    0.0);
                if (magnitude > 0.0) {
                    const double directionEast =
                        static_cast<double>(stateInOut.subductedSlabPullDirectionEast[cellIndex]);
                    const double directionNorth =
                        static_cast<double>(stateInOut.subductedSlabPullDirectionNorth[cellIndex]);
                    const double directionNorm = std::hypot(directionEast, directionNorth);
                    if (directionNorm > 1.0e-12) {
                        const double scale = magnitude / directionNorm;
                        priorSlabVectors[cellIndex] = core::addVectors(
                            core::scaleVector(surfaceGrid.cellEastTangents[cellIndex], directionEast * scale),
                            core::scaleVector(surfaceGrid.cellNorthTangents[cellIndex], directionNorth * scale));
                    }
                }
            }
        });

    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellArea = stencil.cellAreaSquareMeters[cellIndex];
                if (!(cellArea > 0.0)) {
                    continue;
                }
                const core::Vector3Double& receiverNormal = surfaceGrid.cellDirections[cellIndex];
                const double retainedArea =
                    std::max(0.0, cellArea - scratch.scaledOutflowVolumesCubicMeters[cellIndex]);
                core::Vector3Double accumulatedVectorMass =
                    core::scaleVector(priorSlabVectors[cellIndex], retainedArea);
                const std::uint8_t incomingCount = stencil.incomingCounts[cellIndex];
                const std::uint32_t* incoming =
                    stencil.incomingEdges.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t edgeIndex = incoming[slot];
                    const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                    const double incomingArea =
                        scratch.donorOutflowScales[donorCell] * stencil.edgeSafeFlowAreaSquareMeters[edgeIndex];
                    if (!(incomingArea > 0.0)) {
                        continue;
                    }
                    const core::Vector3Double& donorVector = priorSlabVectors[donorCell];
                    if (donorVector.coordinateX == 0.0 && donorVector.coordinateY == 0.0 &&
                        donorVector.coordinateZ == 0.0) {
                        continue;
                    }
                    const core::Vector3Double transportedVector = parallelTransportTangentVectorOnSphere(
                        donorVector, surfaceGrid.cellDirections[donorCell], receiverNormal);
                    accumulatedVectorMass =
                        core::addVectors(accumulatedVectorMass, core::scaleVector(transportedVector, incomingArea));
                }

                const core::Vector3Double updatedVector = core::projectOntoTangentPlane(
                    core::scaleVector(accumulatedVectorMass, 1.0 / cellArea), receiverNormal);
                const double updatedMagnitude = core::computeVectorLength(updatedVector);
                if (updatedMagnitude > 1.0e-12 && std::isfinite(updatedMagnitude)) {
                    stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex] =
                        static_cast<float>(updatedMagnitude);
                    stateInOut.subductedSlabPullDirectionEast[cellIndex] = static_cast<float>(
                        core::computeDotProduct(updatedVector, surfaceGrid.cellEastTangents[cellIndex]) /
                        updatedMagnitude);
                    stateInOut.subductedSlabPullDirectionNorth[cellIndex] = static_cast<float>(
                        core::computeDotProduct(updatedVector, surfaceGrid.cellNorthTangents[cellIndex]) /
                        updatedMagnitude);
                } else {
                    stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex] = 0.0F;
                    stateInOut.subductedSlabPullDirectionEast[cellIndex] = 0.0F;
                    stateInOut.subductedSlabPullDirectionNorth[cellIndex] = 0.0F;
                }
            }
        });
}

} // namespace

std::vector<double> aggregateSurfaceCellQuantityToMantleColumns(
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, std::span<const double> cellQuantities) {
    std::vector<double> columnTotals;
    const std::size_t cellCount = cellQuantities.size();
    if (mapping.mantleColumnCount == 0U || cellCount == 0U) {
        return columnTotals;
    }
    const bool hasAreaPreservingWeights =
        mapping.barycentricMantleColumns.size() == cellCount && mapping.areaPreservingMantleWeights.size() == cellCount;
    const bool hasParentColumnFallback = mapping.parentMantleColumnBySurfaceCell.size() == cellCount;
    if (!hasAreaPreservingWeights && !hasParentColumnFallback) {
        return columnTotals;
    }

    std::vector<world::CompensatedSum> columnSums(mapping.mantleColumnCount);
    bool hasAnyPositive = false;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        distributeSurfaceCellQuantityToMantleColumns(
            mapping, cellIndex, cellQuantities[cellIndex], hasAreaPreservingWeights, hasParentColumnFallback,
            [&](std::uint32_t mantleColumn, double columnContribution) {
                world::accumulate(columnSums[mantleColumn], columnContribution);
                hasAnyPositive = true;
            });
    }
    if (hasAnyPositive) {
        columnTotals.resize(mapping.mantleColumnCount, 0.0);
        for (std::uint32_t columnIndex = 0U; columnIndex < mapping.mantleColumnCount; ++columnIndex) {
            columnTotals[columnIndex] = world::combined(columnSums[columnIndex]);
        }
    }
    return columnTotals;
}

StratigraphicPetrologySummary evolveCrustalStratigraphy(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, const CrustalSurfaceConfiguration& configuration,
    CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue, std::vector<double>* trenchFlexuralDrawdownMetersOut,
    bool refreshAiryElevationsAtEnd) {
    const bool enableSubductionAndContinents =
        configuration.enableSubductionAndContinents &&
        planetInitialization::isSubductionAndContinentsEnabled(configuration.physicsStage);
    (void)depositNewlyDifferentiatedColumnCrust(surfaceGrid, mapping, inputs, stateInOut, workQueue, &lookup,
                                                enableSubductionAndContinents);

    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t edgeCount = surfaceGrid.edges.size();
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    std::vector<double> edgeNormalSpeeds(edgeCount, 0.0);

    const bool hasEdgeNormalSpeedOverride = inputs.edgeNormalSpeedsMetersPerSecondOverride.size() == edgeCount;
    const bool hasDoubleVelocityOverride = inputs.plateVelocityEastMetersPerSecondOverride.size() == cellCount &&
                                           inputs.plateVelocityNorthMetersPerSecondOverride.size() == cellCount;
    if (hasEdgeNormalSpeedOverride) {
        std::ranges::copy(inputs.edgeNormalSpeedsMetersPerSecondOverride, edgeNormalSpeeds.begin());
    } else {
        dispatchStratigraphyAdvectionChunks(
            edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t first = edge.firstCellIndex;
                    const std::uint32_t second = edge.secondCellIndex;
                    const double firstEast =
                        hasDoubleVelocityOverride
                            ? inputs.plateVelocityEastMetersPerSecondOverride[first]
                            : static_cast<double>(stateInOut.plateVelocityEastMetersPerSecond[first]);
                    const double firstNorth =
                        hasDoubleVelocityOverride
                            ? inputs.plateVelocityNorthMetersPerSecondOverride[first]
                            : static_cast<double>(stateInOut.plateVelocityNorthMetersPerSecond[first]);
                    const double secondEast =
                        hasDoubleVelocityOverride
                            ? inputs.plateVelocityEastMetersPerSecondOverride[second]
                            : static_cast<double>(stateInOut.plateVelocityEastMetersPerSecond[second]);
                    const double secondNorth =
                        hasDoubleVelocityOverride
                            ? inputs.plateVelocityNorthMetersPerSecondOverride[second]
                            : static_cast<double>(stateInOut.plateVelocityNorthMetersPerSecond[second]);
                    const core::Vector3Double velocityFirst =
                        core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[first], firstEast),
                                         core::scaleVector(surfaceGrid.cellNorthTangents[first], firstNorth));
                    const core::Vector3Double velocitySecond =
                        core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[second], secondEast),
                                         core::scaleVector(surfaceGrid.cellNorthTangents[second], secondNorth));
                    edgeNormalSpeeds[edgeIndex] =
                        0.5 * (core::computeDotProduct(velocityFirst, edge.outwardTangentFromFirst) -
                               core::computeDotProduct(velocitySecond, edge.outwardTangentFromSecond));
                }
            });
    }

    std::vector<double> cellOutflowCourant(cellCount, 0.0);
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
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

    double accretedRidgeBasaltVolumeCubicMeters = 0.0;
    double accretedRidgeBasaltMassKilograms = 0.0;
    std::vector<double> columnRidgeAccretedBasaltMassKilograms;
    std::vector<float> cellSeafloorCreationFraction(cellCount, 0.0F);
    double maximumAdvectionRelativeError = 0.0;
    if (maximumCourant > 0.0 && durationSeconds > 0.0) {
        const double targetCourant = std::max(configuration.maximumAdvectionCourantNumber, 0.05);
        const std::uint32_t substepCount = static_cast<std::uint32_t>(
            std::clamp(std::ceil(maximumCourant / targetCourant), 1.0,
                       static_cast<double>(std::max<std::uint32_t>(configuration.maximumAdvectionSubsteps, 1U))));
        const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);
        const PrecomputedAdvectionStencil advectionStencil = buildPrecomputedAdvectionStencil(
            surfaceGrid, planetRadiusMeters, edgeNormalSpeeds, substepDurationSeconds, workQueue);
        LayerAdvectionScratch advectionScratch{};

        std::array<bool, crustalStratigraphyLayerCount> layerHasMatter{};
        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
             ++layerIndex) {
            layerHasMatter[layerIndex] =
                std::ranges::any_of(stateInOut.layerThicknessMeters[layerIndex], [](float thickness) noexcept {
                    return thickness > 0.0F;
                });
        }
        bool hasAnyPlasticDamage = stateInOut.plasticDamage.size() == cellCount &&
                                   std::ranges::any_of(stateInOut.plasticDamage, [](float damage) noexcept {
                                       return damage > 0.0F;
                                   });
        const bool hasThermalLithosphere = stateInOut.thermalLithosphereThicknessMeters.size() == cellCount;
        const bool hasAnyDepletedKeel =
            stateInOut.depletedMantleKeelThicknessMeters.size() == cellCount &&
            std::ranges::any_of(stateInOut.depletedMantleKeelThicknessMeters, [](float thickness) noexcept {
                return thickness > 0.0F;
            });
        const bool hasAnySlabPullMemory =
            stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.size() == cellCount &&
            stateInOut.subductedSlabPullDirectionEast.size() == cellCount &&
            stateInOut.subductedSlabPullDirectionNorth.size() == cellCount &&
            std::ranges::any_of(stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter,
                                [](float slabBuoyancy) noexcept {
                                    return slabBuoyancy > 0.0F;
                                });
        std::array<bool, crustalStratigraphyLayerCount> layerHasBoundWater{};
        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
             ++layerIndex) {
            layerHasBoundWater[layerIndex] =
                stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex].size() == cellCount &&
                std::ranges::any_of(stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex],
                                    [](float waterMassPerArea) noexcept {
                                        return waterMassPerArea > 0.0F;
                                    });
        }

        std::vector<double> cellAccretedMassKilograms(cellCount, 0.0);
        world::CompensatedSum totalAccretedVolume{};
        world::CompensatedSum totalAccretedMass{};
        constexpr double maximumThermalLithosphereThicknessMeters = 120000.0;

        for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
            for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
                 ++layerIndex) {
                if (!layerHasMatter[layerIndex]) {
                    continue;
                }
                const FluxCorrectedAdvectionStepMetrics substepMetrics =
                    advectLayerFluxCorrectedTransport(advectionStencil, lookup, cellCount, edgeCount, layerIndex,
                                                      stateInOut, advectionScratch, workQueue);
                maximumAdvectionRelativeError =
                    std::max(maximumAdvectionRelativeError, substepMetrics.volumeConservationRelativeError);
            }
            if (hasAnyDepletedKeel) {
                const FluxCorrectedAdvectionStepMetrics keelSubstepMetrics =
                    advectExtensiveScalarFluxCorrectedTransport(advectionStencil, cellCount, edgeCount,
                                                                stateInOut.depletedMantleKeelThicknessMeters,
                                                                advectionScratch, workQueue);
                maximumAdvectionRelativeError =
                    std::max(maximumAdvectionRelativeError, keelSubstepMetrics.volumeConservationRelativeError);
            }
            for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
                 ++layerIndex) {
                if (!layerHasBoundWater[layerIndex]) {
                    continue;
                }
                const FluxCorrectedAdvectionStepMetrics waterSubstepMetrics =
                    advectExtensiveScalarFluxCorrectedTransport(
                        advectionStencil, cellCount, edgeCount,
                        stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex], advectionScratch, workQueue);
                maximumAdvectionRelativeError =
                    std::max(maximumAdvectionRelativeError, waterSubstepMetrics.volumeConservationRelativeError);
            }
            if (hasAnyPlasticDamage) {
                advectIntensiveScalarSlopeLimitedGather(advectionStencil, cellCount, edgeCount,
                                                        stateInOut.plasticDamage, 0.0, 1.0, advectionScratch,
                                                        workQueue);
            }
            if (hasThermalLithosphere) {
                advectIntensiveScalarSlopeLimitedGather(
                    advectionStencil, cellCount, edgeCount, stateInOut.thermalLithosphereThicknessMeters, 0.0,
                    maximumThermalLithosphereThicknessMeters, advectionScratch, workQueue);
            }
            if (hasAnySlabPullMemory) {
                advectSlabPullMemoryTangentVectorConservative(surfaceGrid, advectionStencil, cellCount, stateInOut,
                                                              advectionScratch, workQueue);
            }

            const RidgeDecompressionSubstepSummary ridgeSummary = applyContinuousRidgeDecompressionSubstep(
                cellCount, advectionStencil, lookup, inputs, substepDurationSeconds, stateInOut,
                cellAccretedMassKilograms, workQueue, &cellSeafloorCreationFraction);
            if (ridgeSummary.accretedVolumeCubicMeters > 0.0) {
                layerHasMatter[lowerCrustLayerIndex] = true;
                world::accumulate(totalAccretedVolume, ridgeSummary.accretedVolumeCubicMeters);
                world::accumulate(totalAccretedMass, ridgeSummary.accretedMassKilograms);
            }
        }

        accretedRidgeBasaltVolumeCubicMeters = world::combined(totalAccretedVolume);
        accretedRidgeBasaltMassKilograms = world::combined(totalAccretedMass);
        if (accretedRidgeBasaltMassKilograms > 0.0) {
            columnRidgeAccretedBasaltMassKilograms =
                aggregateSurfaceCellQuantityToMantleColumns(mapping, cellAccretedMassKilograms);
        }
    } else {
        advanceOceanicThermalLithosphereCooling(cellCount, inputs.fluidMobilityFactors, durationSeconds,
                                                stateInOut.thermalLithosphereThicknessMeters, workQueue, &lookup);
    }

    // Thermally erode depleted harzburgite cratonic keel where 100 km mantle temperature exceeds solidus
    // (localThermalKeelSurvival < 1.0) and enforce the physical deep convecting mantle mixing ceiling (~120 km;
    // Capitanio et al. 2020; Pearson et al. 2021).
    if (enableSubductionAndContinents && durationSeconds > 0.0 &&
        stateInOut.depletedMantleKeelThicknessMeters.size() == cellCount) {
        const bool hasThermalSurvival = inputs.localThermalKeelSurvivalFactors.size() == cellCount;
        dispatchStratigraphyAdvectionChunks(
            cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const double currentKeel =
                        std::max(static_cast<double>(stateInOut.depletedMantleKeelThicknessMeters[cellIndex]), 0.0);
                    if (!(currentKeel > 0.0)) {
                        continue;
                    }
                    double updatedKeel = std::min(currentKeel, maximumDepletedMantleKeelThicknessMeters);
                    if (hasThermalSurvival) {
                        const double thermalSurvival =
                            std::clamp(inputs.localThermalKeelSurvivalFactors[cellIndex], 0.0, 1.0);
                        if (thermalSurvival < 1.0) {
                            const double erosionExponent = std::min(((1.0 - thermalSurvival) * durationSeconds) /
                                                                        depletedKeelThermalErosionTimescaleSeconds,
                                                                    60.0);
                            updatedKeel *= std::exp(-erosionExponent);
                        }
                    }
                    stateInOut.depletedMantleKeelThicknessMeters[cellIndex] = static_cast<float>(updatedKeel);
                }
            });
    }

    // P1-02: Recompute post-advection, post-rejuvenation, post-cooling thermal negative buoyancy (including Jordan
    // 1978 depleted harzburgite keel chemical buoyancy offset) and consistent lithosphere thickness before subduction,
    // petrology, and channel flow so cooling, keel advection, and ridge rejuvenation take effect on the same step.
    StratigraphyEvolutionInputs postCoolingInputs = inputs;
    std::vector<double> updatedThermalNegativeBuoyancyMass;
    std::vector<double> updatedLithosphereThicknessMeters;
    if (stateInOut.thermalLithosphereThicknessMeters.size() == cellCount) {
        const bool hasFluidMobility = inputs.fluidMobilityFactors.size() == cellCount;
        const bool hasDepletedKeel = stateInOut.depletedMantleKeelThicknessMeters.size() == cellCount;
        const bool hasThermalSurvival = inputs.localThermalKeelSurvivalFactors.size() == cellCount;
        const bool hasBuoyancyPerThickness = inputs.thermalNegativeBuoyancyPerThicknessMeter.size() == cellCount;
        const bool canDeriveBuoyancyFallback = !hasBuoyancyPerThickness &&
                                               inputs.thermalNegativeBuoyancyMassPerSquareMeter.empty() &&
                                               inputs.upperMantleDensityKilogramsPerCubicMeter.size() == cellCount &&
                                               inputs.upperMantleTemperatureKelvin.size() == cellCount &&
                                               stateInOut.surfaceSkinTemperatureKelvin.size() == cellCount;
        const auto* basementEquation = (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                                           ? lookup.equations[lookup.defaultMantleSpeciesKey]
                                           : nullptr;
        double lockupTemperatureKelvin = 0.0;
        bool hasLockupTemperature = false;
        if (basementEquation != nullptr) {
            const double solidusKelvin = basementEquation->solidus.referenceTemperatureKelvin;
            const double liquidusKelvin = basementEquation->liquidus.has_value()
                                              ? basementEquation->liquidus->referenceTemperatureKelvin
                                              : (solidusKelvin + std::max(basementEquation->meltingBandKelvin, 50.0));
            lockupTemperatureKelvin =
                solidusKelvin + (std::clamp(basementEquation->meltPercolationThreshold, 0.0, 1.0) *
                                 std::max(0.0, liquidusKelvin - solidusKelvin));
            hasLockupTemperature = true;
        }
        if (hasBuoyancyPerThickness || canDeriveBuoyancyFallback) {
            updatedThermalNegativeBuoyancyMass.resize(cellCount, 0.0);
            const double mantleThermalExpansion =
                (basementEquation != nullptr && basementEquation->thermalExpansionCoefficientPerKelvin > 0.0)
                    ? basementEquation->thermalExpansionCoefficientPerKelvin
                    : 3.0e-5;
            dispatchStratigraphyAdvectionChunks(
                cellCount, workQueue,
                [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                    for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                        const double solidCoherence =
                            hasFluidMobility ? std::clamp(1.0 - inputs.fluidMobilityFactors[cellIndex], 0.0, 1.0) : 1.0;
                        const double updatedThermalThickness =
                            std::max(static_cast<double>(stateInOut.thermalLithosphereThicknessMeters[cellIndex]), 0.0);
                        double rawThermalNegativeBuoyancyMass = 0.0;
                        if (hasBuoyancyPerThickness) {
                            rawThermalNegativeBuoyancyMass =
                                std::max(inputs.thermalNegativeBuoyancyPerThicknessMeter[cellIndex], 0.0) *
                                updatedThermalThickness;
                        } else {
                            const double safeMantleDensity =
                                std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[cellIndex], 1.0);
                            const double skinTemperature = std::max(
                                static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 100.0);
                            const double mantleTemperature = inputs.upperMantleTemperatureKelvin[cellIndex];
                            double solidBaseTemperature = mantleTemperature;
                            if (hasLockupTemperature && lockupTemperatureKelvin > skinTemperature) {
                                solidBaseTemperature = std::min(mantleTemperature, lockupTemperatureKelvin);
                            }
                            const double linearThermalDeficitKelvin =
                                0.5 * std::max(0.0, solidBaseTemperature - skinTemperature);
                            rawThermalNegativeBuoyancyMass = safeMantleDensity * mantleThermalExpansion *
                                                             linearThermalDeficitKelvin * solidCoherence *
                                                             updatedThermalThickness;
                        }
                        const double keelThickness =
                            hasDepletedKeel ? std::clamp(static_cast<double>(
                                                             stateInOut.depletedMantleKeelThicknessMeters[cellIndex]),
                                                         0.0, maximumDepletedMantleKeelThicknessMeters)
                                            : 0.0;
                        const double thermalSurvival =
                            hasThermalSurvival ? std::clamp(inputs.localThermalKeelSurvivalFactors[cellIndex], 0.0, 1.0)
                                               : 1.0;
                        const double keelChemicalBuoyancyMass =
                            depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter * keelThickness * solidCoherence *
                            thermalSurvival;
                        updatedThermalNegativeBuoyancyMass[cellIndex] =
                            std::max(0.0, rawThermalNegativeBuoyancyMass - keelChemicalBuoyancyMass);
                    }
                });
            postCoolingInputs.thermalNegativeBuoyancyMassPerSquareMeter = updatedThermalNegativeBuoyancyMass;
        }
        if (inputs.lithosphereThicknessMeters.size() == cellCount) {
            updatedLithosphereThicknessMeters.resize(cellCount, 0.0);
            const bool hasMantleDensity = inputs.upperMantleDensityKilogramsPerCubicMeter.size() == cellCount;
            const bool hasMantleTemperature = inputs.upperMantleTemperatureKelvin.size() == cellCount;
            const bool hasSkinTemperature = stateInOut.surfaceSkinTemperatureKelvin.size() == cellCount;
            dispatchStratigraphyAdvectionChunks(
                cellCount, workQueue,
                [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                    for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                        const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                        const double solidCoherence =
                            hasFluidMobility ? std::clamp(1.0 - inputs.fluidMobilityFactors[currentCell], 0.0, 1.0)
                                             : 1.0;
                        const double updatedThermalThickness = std::max(
                            static_cast<double>(stateInOut.thermalLithosphereThicknessMeters[currentCell]), 0.0);
                        const double keelThickness =
                            hasDepletedKeel ? std::clamp(static_cast<double>(
                                                             stateInOut.depletedMantleKeelThicknessMeters[currentCell]),
                                                         0.0, maximumDepletedMantleKeelThicknessMeters)
                                            : 0.0;
                        const double thermalSurvival =
                            hasThermalSurvival
                                ? std::clamp(inputs.localThermalKeelSurvivalFactors[currentCell], 0.0, 1.0)
                                : 1.0;
                        const double effectiveKeelMeters = keelThickness * solidCoherence * thermalSurvival;
                        const double rawKeelProgress =
                            std::clamp(effectiveKeelMeters / matureDepletedKeelThicknessMeters, 0.0, 1.0);
                        const double cratonicKeelFactor =
                            rawKeelProgress * rawKeelProgress * (3.0 - (2.0 * rawKeelProgress));
                        const double safeMantleDensity =
                            hasMantleDensity
                                ? std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0)
                                : lookup.defaultMantleDensityKilogramsPerCubicMeter;
                        const double crustalThickness = computeCellTotalCrustalThicknessMeters(stateInOut, currentCell);
                        const double buoyantDifferentiatedThickness = computeCellBuoyantDifferentiatedThicknessMeters(
                            stateInOut, lookup, currentCell, safeMantleDensity);
                        double crustalThermalSolidity = 1.0;
                        if (hasMantleTemperature && hasSkinTemperature) {
                            const double skinTemperature = std::max(
                                static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[currentCell]), 100.0);
                            const double mantleTemperature = inputs.upperMantleTemperatureKelvin[currentCell];
                            double solidBaseTemperature = mantleTemperature;
                            if (hasLockupTemperature && lockupTemperatureKelvin > skinTemperature) {
                                solidBaseTemperature = std::min(mantleTemperature, lockupTemperatureKelvin);
                            }
                            crustalThermalSolidity =
                                computeCrustalThermalSolidityFactor(solidBaseTemperature, skinTemperature);
                        }
                        // Symmetric mechanical lithosphere thickness composition identical to PopulateThinShellInputs
                        // so both post-advection thinning (e.g. ridge opening) and thickening take effect immediately.
                        const double mechanicalNonThermalFloorMeters =
                            computeMechanicalLithosphereNonThermalFloorMeters(
                                crustalThickness, buoyantDifferentiatedThickness, cratonicKeelFactor,
                                crustalThermalSolidity, thermalSurvival);
                        updatedLithosphereThicknessMeters[currentCell] =
                            composeEffectiveMechanicalLithosphereThicknessMeters(
                                solidCoherence * updatedThermalThickness, effectiveKeelMeters,
                                mechanicalNonThermalFloorMeters);
                    }
                });
            postCoolingInputs.lithosphereThicknessMeters = updatedLithosphereThicknessMeters;
        }
    }

    std::vector<double> localTrenchDrawdown;
    std::vector<double>& trenchDrawdown =
        (trenchFlexuralDrawdownMetersOut != nullptr) ? *trenchFlexuralDrawdownMetersOut : localTrenchDrawdown;
    std::vector<double> cellColdSlabThermalDeficitJoules;
    std::vector<float> cellSubductedCrustFraction(cellCount, 0.0F);
    ConvergentSubductionSummary subductionSummary{};
    StratigraphicPetrologySummary petrologySummary{};
    CrustalChannelFlowSummary channelFlowSummary{};
    if (enableSubductionAndContinents) {
        subductionSummary = applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, postCoolingInputs, durationSeconds, stateInOut, &trenchDrawdown, workQueue,
            &cellColdSlabThermalDeficitJoules, &mapping, &cellSubductedCrustFraction);

        petrologySummary = applyStratigraphicMetamorphismAndAnatexis(surfaceGrid, lookup, postCoolingInputs,
                                                                     durationSeconds, stateInOut, workQueue, &mapping);

        channelFlowSummary = solveImplicitCrustalChannelFlow(surfaceGrid, lookup, postCoolingInputs, durationSeconds,
                                                             stateInOut, workQueue);
    }

    // Keep Rayleigh-Taylor delaminated roots, thermal ablation, and net subducted-slab return strictly separate.
    petrologySummary.subductedCrustVolumeCubicMeters = subductionSummary.subductedCrustVolumeCubicMeters;
    petrologySummary.subductedCrustMassKilograms = subductionSummary.subductedCrustMassKilograms;
    petrologySummary.subductionMantleRecycledVolumeCubicMeters = subductionSummary.mantleRecycledVolumeCubicMeters;
    petrologySummary.subductionMantleRecycledMassKilograms = subductionSummary.mantleRecycledMassKilograms;
    petrologySummary.arcEmplacedCrustVolumeCubicMeters = subductionSummary.arcEmplacedVolumeCubicMeters;
    petrologySummary.arcEmplacedCrustMassKilograms = subductionSummary.arcEmplacedMassKilograms;
    petrologySummary.subductedBoundWaterMassKilograms = subductionSummary.subductedBoundWaterMassKilograms;
    petrologySummary.arcRetainedWaterMassKilograms = subductionSummary.arcRetainedWaterMassKilograms;
    petrologySummary.degassedWaterMassKilograms += subductionSummary.degassedWaterMassKilograms;
    petrologySummary.mantleRecycledWaterMassKilograms += subductionSummary.mantleRecycledWaterMassKilograms;
    petrologySummary.columnSubductionRecycledMasses = std::move(subductionSummary.columnSubductionRecycledMasses);
    petrologySummary.accretedRidgeBasaltVolumeCubicMeters = accretedRidgeBasaltVolumeCubicMeters;
    petrologySummary.accretedRidgeBasaltMassKilograms = accretedRidgeBasaltMassKilograms;
    petrologySummary.columnRidgeAccretedBasaltMassKilograms = std::move(columnRidgeAccretedBasaltMassKilograms);
    petrologySummary.cellSubductedCrustFraction = std::move(cellSubductedCrustFraction);
    petrologySummary.cellSeafloorCreationFraction = std::move(cellSeafloorCreationFraction);
    if (cellColdSlabThermalDeficitJoules.size() == cellCount) {
        petrologySummary.columnColdSlabThermalDeficitJoules =
            aggregateSurfaceCellQuantityToMantleColumns(mapping, cellColdSlabThermalDeficitJoules);
    }
    petrologySummary.channelFlowTransportedVolumeCubicMeters = channelFlowSummary.transportedCrustVolumeCubicMeters;
    petrologySummary.channelFlowAttemptedActiveStep = channelFlowSummary.attemptedActiveStep;
    petrologySummary.channelFlowKktSignViolationCount = channelFlowSummary.kktSignViolationCount;
    petrologySummary.channelFlowDonorClampSubstepCount = channelFlowSummary.donorClampSubstepCount;
    petrologySummary.channelFlowAiryOvershootSubstepCount = channelFlowSummary.airyOvershootSubstepCount;
    petrologySummary.channelFlowUnconvergedSubstepCount = channelFlowSummary.unconvergedSubstepCount;
    petrologySummary.maximumAdvectionVolumeConservationRelativeError = maximumAdvectionRelativeError;
    petrologySummary.activeSubductionTrenchCellCount = subductionSummary.activeTrenchCellCount;
    petrologySummary.activeVolcanicArcCellCount = subductionSummary.activeArcCellCount;
    petrologySummary.arcFluxFiftyPercentAreaFraction = subductionSummary.arcFluxFiftyPercentAreaFraction;
    petrologySummary.arcFluxNinetyPercentAreaFraction = subductionSummary.arcFluxNinetyPercentAreaFraction;

    if (refreshAiryElevationsAtEnd) {
        std::vector<double> effectiveDynamicTopography(inputs.dynamicTopographyMeters.begin(),
                                                       inputs.dynamicTopographyMeters.end());
        if (effectiveDynamicTopography.size() == cellCount && trenchDrawdown.size() == cellCount) {
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                effectiveDynamicTopography[cellIndex] += trenchDrawdown[cellIndex];
            }
        }
        refreshCrustalAiryElevations(surfaceGrid, lookup, inputs.upperMantleDensityKilogramsPerCubicMeter,
                                     effectiveDynamicTopography, stateInOut, workQueue);
    }
    return petrologySummary;
}

} // namespace derivean::simulation::crustalSurface
