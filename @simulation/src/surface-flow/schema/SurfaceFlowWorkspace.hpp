#pragma once

#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::surfaceFlow {

// Reusable scratch storage for allocation-free 60 Hz real-time local surface-flow steps.
struct SurfaceFlowWorkspace {
    std::vector<double> cellEffectiveViscositiesPascalSeconds;
    std::vector<double> cellLogEffectiveViscosities;
    std::vector<double> initialHeadsMeters;
    std::vector<double> edgeWetDepthsMeters;
    std::vector<double> edgeDragFactors;
    std::vector<double> edgeConductivitiesCubicMetersPerSecond;
    std::vector<double> edgeMatrixWeightsSquareMeters;
    std::vector<double> edgeViscositiesPascalSeconds;
    std::vector<double> edgeDensitiesKilogramsPerCubicMeter;
    std::vector<double> edgeExplicitDischargesSquareMetersPerSecond;
    std::vector<double> edgeVolumeFluxesCubicMeters;
    std::vector<double> edgeViscousHeatingJoules;

    std::vector<double> cellOutflowLimiterScales;
    std::vector<double> diagonalEntriesSquareMeters;
    std::vector<double> rightHandSideCubicMeters;
    std::vector<double> deltaDepthMeters;
    std::vector<double> boundaryVolumeFluxesCubicMeters;

    std::vector<std::size_t> compressedRowOffsets;
    std::vector<std::uint32_t> compressedNeighborCells;
    std::vector<std::uint32_t> compressedSortedEdgeIndices;
    std::vector<double> compressedNeighborWeights;
    std::size_t cachedCompressedCellCount = 0U;
    std::size_t cachedCompressedEdgeCount = 0U;
    std::size_t cachedCompressedIncidenceCount = 0U;
    std::uint64_t cachedCompressedTopologyHash = 0U;
    bool hasCachedCompressedTopology = false;
    bool hasPreparedCompressedMatrix = false;
    bool usedAlgebraicMultigrid = false;

    double initialMobileVolumeCubicMeters = 0.0;
    double initialTotalVolumeCubicMeters = 0.0;
    double initialTotalMassKilograms = 0.0;

    std::vector<double> inverseDiagonal;
    std::vector<double> residual;
    std::vector<double> preconditionedResidual;
    std::vector<double> searchDirection;
    std::vector<double> matrixProduct;
    std::vector<double> chunkPartialSums;
    std::vector<double> chunkSecondaryPartialSums;
    std::vector<double> chunkTertiaryPartialSums;
    std::vector<double> chunkMaximumValues;
    std::vector<std::uint8_t> chunkFlags;

    std::vector<double> initialSpecificEnergiesJoulesPerKilogram;
    std::vector<double> cellInflowVolumesCubicMeters;
    std::vector<double> cellInflowMassesKilograms;
    std::vector<double> cellInflowEnergiesJoules;
    std::vector<double> cellOutflowVolumesCubicMeters;
    std::vector<double> nextMobileVolumesCubicMeters;
    std::vector<double> nextMobileMassesKilograms;
    std::vector<double> nextThermalEnergiesJoules;
    std::vector<double> cellViscousHeatingJoules;
    std::vector<double> advectionDiagonalVolumesCubicMeters;
    std::vector<double> advectionMassDensityCurrent;
    std::vector<double> advectionMassDensityNext;
    std::vector<double> advectionEnergyDensityCurrent;
    std::vector<double> advectionEnergyDensityNext;
    std::vector<SurfaceFlowCellState> rollbackCellsSnapshot;
    std::vector<double> rollbackEdgeUnitDischargesSnapshot;
};

} // namespace derivean::simulation::surfaceFlow
