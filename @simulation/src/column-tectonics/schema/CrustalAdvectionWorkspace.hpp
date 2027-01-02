#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "column-tectonics/schema/CellAdvectionGradients.hpp"
#include "column-tectonics/schema/CellAdvectionScalars.hpp"
#include "column-tectonics/schema/CellLithologyTransferSnapshot.hpp"
#include "column-tectonics/schema/CellStratigraphyBatchState.hpp"
#include "column-tectonics/schema/CellTransferSnapshot.hpp"
#include "column-tectonics/schema/CrustalDifferentiationWorkspace.hpp"
#include "column-tectonics/schema/EdgeRawTransferPacket.hpp"
#include "column-tectonics/schema/EdgeSubductionSinkPacket.hpp"
#include "column-tectonics/schema/PreparedAdvectionEdge.hpp"
#include "column-tectonics/schema/PreparedCommitEdge.hpp"
#include "planet-columns/schema/SurfaceFluidAndSoluteExchange.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Reusable workspace hoisted across steps/substeps to eliminate repeated 24 MB allocation and page-fault churn.
struct CrustalAdvectionWorkspace {
    CrustalDifferentiationWorkspace differentiationWorkspace;
    std::vector<CellAdvectionScalars> cellAdvectionScalars;
    std::vector<CellAdvectionGradients> cellAdvectionGradients;
    std::vector<std::uint8_t> cellHasActiveSpreading;
    std::vector<PreparedAdvectionEdge> preparedAdvectionEdges;
    std::vector<PreparedCommitEdge> preparedCommitEdges;
    std::vector<EdgeRawTransferPacket> edgeRawTransfers;
    std::vector<EdgeSubductionSinkPacket> edgeSubductionSinks;
    std::vector<CellTransferSnapshot> cellSnapshots;
    std::vector<CellLithologyTransferSnapshot> cellLithologySnapshots;
    std::vector<CellStratigraphyBatchState> cellStratigraphyBatchState;
    std::vector<double> cellLowerCrustExcessMeters;
    std::vector<double> cellLowerCrustDiffusivitySquareMetersPerSecond;
    std::vector<double> cellEffectiveExcessOrogenMeters;
    std::vector<double> cellEdgeSubductedBasaltMassKilograms;
    std::vector<double> cellExtensionalDivergenceGate;
    std::vector<double> cellLateralDivergenceFraction;
    std::vector<double> chunkMaximumSubstepOutflowFraction;
    std::vector<std::uint8_t> chunkHasActiveOrogen;
    std::vector<std::uint8_t> chunkHasSurfaceIron;
    std::vector<std::uint8_t> chunkHasEdgeSubduction;
    std::vector<std::uint8_t> chunkActiveLithologyMask;
    std::vector<double> chunkSubductedVegetationCarbon;
    std::vector<double> chunkSubductedCarbonateCarbonDioxide;
    std::vector<double> chunkSubductedEvaporiteSalt;
    std::vector<double> chunkSubductedPoreFluid;
    std::vector<planetColumns::SurfaceFluidAndSoluteExchange> chunkSubductedSurfaceExchange;
    std::vector<double> chunkSubductedDeltaVolatileEnergy;
    std::vector<double> chunkSubductedCoreIronMass;
    std::vector<double> chunkSubductedCoreIronEnergy;
    columnStratigraphy::ColumnStratigraphyState preCommitStratigraphy{};
    std::vector<columnStratigraphy::StratigraphicHorizonLayer> spareStratigraphyLayers;

    void resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount, std::size_t edgeChunkCount);

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t minimumEdgeCapacity) noexcept {
        differentiationWorkspace.borrowScratchBuffersFromPool(minimumColumnCapacity, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(cellHasActiveSpreading, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellLowerCrustExcessMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellLowerCrustDiffusivitySquareMetersPerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellEffectiveExcessOrogenMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellEdgeSubductedBasaltMassKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellExtensionalDivergenceGate, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellLateralDivergenceFraction, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        differentiationWorkspace.returnScratchBuffersToPool();
        scratchMemory::returnPooledVector(cellHasActiveSpreading);
        scratchMemory::returnPooledVector(cellLowerCrustExcessMeters);
        scratchMemory::returnPooledVector(cellLowerCrustDiffusivitySquareMetersPerSecond);
        scratchMemory::returnPooledVector(cellEffectiveExcessOrogenMeters);
        scratchMemory::returnPooledVector(cellEdgeSubductedBasaltMassKilograms);
        scratchMemory::returnPooledVector(cellExtensionalDivergenceGate);
        scratchMemory::returnPooledVector(cellLateralDivergenceFraction);
    }
};

} // namespace derivean::simulation::columnTectonics
