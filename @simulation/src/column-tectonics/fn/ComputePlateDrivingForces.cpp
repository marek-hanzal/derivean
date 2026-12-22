#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics::detail {

PlateDrivingForcePreparation preparePlateDrivingForcesAndWarmStart(const planetColumns::PlanetColumns& columns,
                                                                   std::size_t adaptiveCellChunkSize,
                                                                   std::size_t cellChunkCount,
                                                                   PlateVelocityWorkspace& workspace,
                                                                   core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // 1. Common-depth Pratt mantle temperature reference for exact positive GPE (Turcotte & Schubert Eq. 6.382) and
    //    deterministic solid-angle-weighted planetary mean surface temperature for unified dry-vs-wet hydrothermal
    //    fault stiffening matching columnFlexure::computeEffectiveElasticThicknessMeters identically.
    const double referenceMantleTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.mantleTemperatureKelvin, 1600.0, workQueue);
    const double planetaryMeanSurfaceTemperatureKelvin =
        columns.parameters.enableAtmosphere
            ? planetColumns::computeSolidAngleWeightedMean(
                  grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin,
                  cellCount > 0U ? columns.surfaceTemperatureKelvin[0U] : 288.0, workQueue)
            : 288.0;
    const double planetaryHydrationFraction =
        planetColumns::computePlanetarySurfaceHydrationFraction(columns, planetaryMeanSurfaceTemperatureKelvin);
    const double dryYieldStiffeningMultiplier =
        1.0 + dryLithosphereYieldStiffeningFactor * (1.0 - planetaryHydrationFraction);

    workspace.columnPlumeGravitationalPotentialEnergy.resize(cellCount);
    workspace.columnCrustAndLidGravitationalPotentialEnergy.resize(cellCount);
    workspace.columnContinentalSupport.resize(cellCount);
    workspace.columnGravitationalPotentialEnergyStiffness.resize(cellCount);
    workspace.cellDragStiffness.resize(cellCount);
    workspace.cellTotalDragStiffness.resize(cellCount);
    workspace.cellSolidFraction.resize(cellCount);
    workspace.cellBrittleThickness.resize(cellCount);
    workspace.baseRightHandSideNoSlab.resize(cellCount);
    workspace.chunkDragChangedCellCount.resize(cellChunkCount);
    workspace.membraneWorkspace.ensureGeometry(grid);

    std::array<std::uint8_t, planetColumns::deterministicStackChunkCapacity> stackChunkHasMotion{};
    std::vector<std::uint8_t> heapChunkHasMotion;
    std::uint8_t* chunkHasCommittedMotion = stackChunkHasMotion.data();
    if (cellChunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapChunkHasMotion.assign(cellChunkCount, 0U);
        chunkHasCommittedMotion = heapChunkHasMotion.data();
    } else {
        std::fill_n(chunkHasCommittedMotion, cellChunkCount, std::uint8_t{0U});
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localHasMotion = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double solidFraction =
                    1.0 - rheology::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[columnIndex]);
                workspace.cellSolidFraction[columnIndex] = solidFraction;
                workspace.cellBrittleThickness[columnIndex] = columnFracture::computeBrittleLithosphereThicknessMeters(
                    columns.lithosphereThicknessMeters[columnIndex], columns.surfaceTemperatureKelvin[columnIndex],
                    columns.mantleTemperatureKelvin[columnIndex], columns.surfaceLiquidFraction[columnIndex]);
                const auto potentialComponents = planetColumns::computeColumnLithosphericGpeComponents(
                    columns, columnIndex, referenceMantleTemperature);
                workspace.columnPlumeGravitationalPotentialEnergy[columnIndex] =
                    potentialComponents.plumeGpeNewtonsPerMeter;
                workspace.columnCrustAndLidGravitationalPotentialEnergy[columnIndex] =
                    potentialComponents.crustAndLidGpeNewtonsPerMeter;
                workspace.columnContinentalSupport[columnIndex] =
                    potentialComponents.continentalSupportForceNewtonsPerMeter;
                workspace.columnGravitationalPotentialEnergyStiffness[columnIndex] =
                    planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, columnIndex);

                const double asthenosphereViscosity = columnMantle::computeAsthenosphereViscosityPascalSeconds(
                    columns.mantleTemperatureKelvin[columnIndex]);
                workspace.cellDragStiffness[columnIndex] =
                    (asthenosphereViscosity / columnMantle::asthenosphereChannelThicknessMeters) *
                    grid.cellAreasSquareMeters[columnIndex];

                const double velocityEast = columns.plateVelocityEastMetersPerSecond[columnIndex];
                const double velocityNorth = columns.plateVelocityNorthMetersPerSecond[columnIndex];
                if (velocityEast != 0.0 || velocityNorth != 0.0) {
                    localHasMotion = 1U;
                }
                const auto& east = grid.cellEastTangents[columnIndex];
                const auto& north = grid.cellNorthTangents[columnIndex];
                workspace.membraneWorkspace.displacementMeters[columnIndex] =
                    core::addVectors(core::scaleVector(east, velocityEast), core::scaleVector(north, velocityNorth));
            }
            chunkHasCommittedMotion[chunkIndex] = localHasMotion;
        });

    bool hasCommittedPlateVelocity = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        if (chunkHasCommittedMotion[chunkIndex] != 0U) {
            hasCommittedPlateVelocity = true;
            break;
        }
    }

    // Assemble basal mantle drag + solid-weighted gravitational potential energy gradient once (constant across Picard
    // iterations).
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& east = grid.cellEastTangents[cellIndex];
                const auto& north = grid.cellNorthTangents[cellIndex];
                const core::Vector3Double mantleVelocity =
                    core::addVectors(core::scaleVector(east, columns.mantleVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(north, columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
                core::Vector3Double force = core::scaleVector(mantleVelocity, workspace.cellDragStiffness[cellIndex]);

                // Symmetric edge-mean solid fraction and exact pairwise antisymmetric Molnar & Lyon-Caen (1988)
                // continental margin resistance guarantee exact local action-reaction across every edge, zero phantom
                // +grad(F_support) forces, zero reversed ridge-into-continent push, and 100% un-damped oceanic ridge &
                // mantle plume GPE driving forces.
                const double selfSolid = workspace.cellSolidFraction[cellIndex];
                const double selfPlumePotential = workspace.columnPlumeGravitationalPotentialEnergy[cellIndex];
                const double selfCrustAndLidPotential =
                    workspace.columnCrustAndLidGravitationalPotentialEnergy[cellIndex];
                const double selfContinentalSupport = workspace.columnContinentalSupport[cellIndex];
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const auto& edge = grid.edges[edgeIndex];
                    const bool isFirst = (edge.firstCellIndex == cellIndex);
                    const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                    const double edgeSolidWeight = 0.5 * (selfSolid + workspace.cellSolidFraction[neighborIndex]);
                    if (!(edgeSolidWeight > 1.0e-4)) {
                        continue;
                    }
                    const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                    const double plumeDelta =
                        selfPlumePotential - workspace.columnPlumeGravitationalPotentialEnergy[neighborIndex];
                    const double crustAndLidDelta =
                        selfCrustAndLidPotential -
                        workspace.columnCrustAndLidGravitationalPotentialEnergy[neighborIndex];
                    double effectiveCrustAndLidDelta = crustAndLidDelta;
                    if (crustAndLidDelta != 0.0) {
                        const double higherContinentalSupport = crustAndLidDelta > 0.0
                                                                    ? selfContinentalSupport
                                                                    : workspace.columnContinentalSupport[neighborIndex];
                        if (higherContinentalSupport > 0.0) {
                            const double absoluteDelta = std::abs(crustAndLidDelta);
                            const double excessMagnitude = planetColumns::smoothExcessAboveThreshold(
                                absoluteDelta, higherContinentalSupport, 0.10 * higherContinentalSupport);
                            const double boundedExcess = std::min(excessMagnitude, absoluteDelta);
                            effectiveCrustAndLidDelta = crustAndLidDelta > 0.0 ? boundedExcess : -boundedExcess;
                        }
                    }
                    const double potentialPushNewtons =
                        0.5 * edgeSolidWeight * (plumeDelta + effectiveCrustAndLidDelta) * edge.edgeLengthMeters;
                    force = core::addVectors(force, core::scaleVector(tangent, potentialPushNewtons));
                }
                workspace.baseRightHandSideNoSlab[cellIndex] = force;
            }
        });

    return PlateDrivingForcePreparation{
        .dryYieldStiffeningMultiplier = dryYieldStiffeningMultiplier,
        .hasCommittedPlateVelocity = hasCommittedPlateVelocity,
    };
}

} // namespace derivean::simulation::columnTectonics::detail
