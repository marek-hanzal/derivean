#pragma once

#include "scratch-memory/schema/CacheLineAlignedAllocator.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::surfaceFlow {

// Compact 64-byte-aligned SoA cache of hot cell fields packed once during assembleSurfaceFlowSystem to eliminate
// repeated 200-byte AoS SurfaceFlowCellState cache thrashing across edge assembly, flux limiting, and donor gathers.
struct SurfaceFlowCellStructureOfArraysCache {
    scratchMemory::CacheLineAlignedVector<double> bedElevationMeters;
    scratchMemory::CacheLineAlignedVector<double> mobileDepthMeters;
    scratchMemory::CacheLineAlignedVector<double> densityKilogramsPerCubicMeter;
    scratchMemory::CacheLineAlignedVector<double> gravityMetersPerSecondSquared;
    scratchMemory::CacheLineAlignedVector<double> boundaryRelaxationRatePerSecond;
    scratchMemory::CacheLineAlignedVector<double> boundaryPrescribedHeadMeters;
    bool valid = false;

    void resize(std::size_t cellCount) {
        bedElevationMeters.resize(cellCount);
        mobileDepthMeters.resize(cellCount);
        densityKilogramsPerCubicMeter.resize(cellCount);
        gravityMetersPerSecondSquared.resize(cellCount);
        boundaryRelaxationRatePerSecond.resize(cellCount);
        boundaryPrescribedHeadMeters.resize(cellCount);
    }
};

// Reusable scratch storage for allocation-free 60 Hz real-time local surface-flow steps.
struct SurfaceFlowWorkspace {
    SurfaceFlowCellStructureOfArraysCache cellStructureOfArrays;
    double initialTotalThermalEnergyJoules = 0.0;
    bool hasPreparedInitialCellThermals = false;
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
    std::vector<std::uint32_t> drainedDonorEdgeIndices;
    std::vector<double> drainedDonorAdjustedEdgeFluxesCubicMeters;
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
    std::vector<double> cellInflowMassesKilograms;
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
