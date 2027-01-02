#pragma once

#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnMantle {

// Reusable scratch buffers for strictly conservative local upper-mantle thermal energy transport.
// Completely overwritten on every transportMantleThermalEnergy call (zero cross-run state leakage).
struct MantleTransportWorkspace {
    std::vector<double> chunkVelocitySquaredSums;
    std::vector<double> chunkSolidAngleSums;
    std::vector<double> chunkSurfaceTemperatureSums;
    std::vector<double> chunkMantleMassSums;
    std::vector<double> chunkMantleEnergySums;
    std::vector<double> chunkSurfaceAreaSums;
    std::vector<core::Vector3Double> plateVelocityVectorsMetersPerSecond;
    std::vector<double> specificEnthalpyJoulesPerKilogram;
    std::vector<double> edgeMantleFluxSquareMetersPerSecond;
    std::vector<double> edgePlateFluxSquareMetersPerSecond;
    std::vector<double> edgePlateConvergenceAreaRateSquareMetersPerSecond;
    std::vector<double> edgePlateSpeedPerimeterScaleSquareMetersPerSecond;
    std::vector<double> edgeMantleMassRateKilogramsPerSecond;
    std::vector<double> edgePlateCouetteMassRateKilogramsPerSecond;
    std::vector<double> edgeMantleMassExchangeKilograms;
    std::vector<double> edgeAdvectionMassExchangeKilograms;
    std::vector<double> edgeEnergyFluxJoules;
    std::vector<double> cellMantleDivergencePerSecond;
    std::vector<double> cellPlateDivergencePerSecond;
    std::vector<double> cellPlateConvergencePerSecond;
    std::vector<double> cellMaximumAdvectiveRatePerSecond;
    std::vector<double> cellAdvectionFluxScale;
    std::vector<double> cellEnergyDeltaJoules;
    std::vector<double> cellEnergyPositivityScale;
    std::vector<double> cellOverturningCoolingScale;
    std::vector<double> cellInsulatingLidBlanketingFactor;
    std::vector<double> cellBoundaryLayerSourceSpecificEnthalpy;
    std::vector<double> cellBoundaryLayerPotentialSpecificEnthalpy;
    std::vector<double> cellMassWeightsSquareMeters;
    std::vector<double> enthalpyAnomalyInputJoulesPerKilogram;
    std::vector<double> diffusedEnthalpyAnomalyJoulesPerKilogram;
    std::vector<double> chunkMaximumAdvectiveRate;
    std::vector<double> chunkMaximumAbsoluteBoundarySource;
    std::vector<double> chunkMaximumAbsoluteAnomaly;
    std::vector<std::uint8_t> chunkNeedsPositivityLimiting;
    std::vector<std::uint8_t> cellIsFineFlags;
    std::vector<std::uint8_t> edgeIsActiveFlags;
    std::vector<std::uint8_t> cellIsActiveOrHaloFlags;
    std::vector<std::uint32_t> activeAndHaloCellIndices;
    std::vector<std::uint32_t> activeEdgeIndices;
    std::vector<std::uint32_t> compactionChunkCounts;
    std::vector<std::uint32_t> compactionChunkOffsets;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t minimumEdgeCapacity) noexcept {
        scratchMemory::borrowPooledVector(plateVelocityVectorsMetersPerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(specificEnthalpyJoulesPerKilogram, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(edgeMantleFluxSquareMetersPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgePlateFluxSquareMetersPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgePlateConvergenceAreaRateSquareMetersPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgePlateSpeedPerimeterScaleSquareMetersPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeMantleMassRateKilogramsPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgePlateCouetteMassRateKilogramsPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeMantleMassExchangeKilograms, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeAdvectionMassExchangeKilograms, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeEnergyFluxJoules, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(cellMantleDivergencePerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellPlateDivergencePerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellPlateConvergencePerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellMaximumAdvectiveRatePerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellAdvectionFluxScale, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellEnergyDeltaJoules, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellEnergyPositivityScale, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellOverturningCoolingScale, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellInsulatingLidBlanketingFactor, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBoundaryLayerSourceSpecificEnthalpy, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBoundaryLayerPotentialSpecificEnthalpy, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellMassWeightsSquareMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(enthalpyAnomalyInputJoulesPerKilogram, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(diffusedEnthalpyAnomalyJoulesPerKilogram, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellIsFineFlags, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(edgeIsActiveFlags, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(cellIsActiveOrHaloFlags, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(activeAndHaloCellIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(activeEdgeIndices, minimumEdgeCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(plateVelocityVectorsMetersPerSecond);
        scratchMemory::returnPooledVector(specificEnthalpyJoulesPerKilogram);
        scratchMemory::returnPooledVector(edgeMantleFluxSquareMetersPerSecond);
        scratchMemory::returnPooledVector(edgePlateFluxSquareMetersPerSecond);
        scratchMemory::returnPooledVector(edgePlateConvergenceAreaRateSquareMetersPerSecond);
        scratchMemory::returnPooledVector(edgePlateSpeedPerimeterScaleSquareMetersPerSecond);
        scratchMemory::returnPooledVector(edgeMantleMassRateKilogramsPerSecond);
        scratchMemory::returnPooledVector(edgePlateCouetteMassRateKilogramsPerSecond);
        scratchMemory::returnPooledVector(edgeMantleMassExchangeKilograms);
        scratchMemory::returnPooledVector(edgeAdvectionMassExchangeKilograms);
        scratchMemory::returnPooledVector(edgeEnergyFluxJoules);
        scratchMemory::returnPooledVector(cellMantleDivergencePerSecond);
        scratchMemory::returnPooledVector(cellPlateDivergencePerSecond);
        scratchMemory::returnPooledVector(cellPlateConvergencePerSecond);
        scratchMemory::returnPooledVector(cellMaximumAdvectiveRatePerSecond);
        scratchMemory::returnPooledVector(cellAdvectionFluxScale);
        scratchMemory::returnPooledVector(cellEnergyDeltaJoules);
        scratchMemory::returnPooledVector(cellEnergyPositivityScale);
        scratchMemory::returnPooledVector(cellOverturningCoolingScale);
        scratchMemory::returnPooledVector(cellInsulatingLidBlanketingFactor);
        scratchMemory::returnPooledVector(cellBoundaryLayerSourceSpecificEnthalpy);
        scratchMemory::returnPooledVector(cellBoundaryLayerPotentialSpecificEnthalpy);
        scratchMemory::returnPooledVector(cellMassWeightsSquareMeters);
        scratchMemory::returnPooledVector(enthalpyAnomalyInputJoulesPerKilogram);
        scratchMemory::returnPooledVector(diffusedEnthalpyAnomalyJoulesPerKilogram);
        scratchMemory::returnPooledVector(cellIsFineFlags);
        scratchMemory::returnPooledVector(edgeIsActiveFlags);
        scratchMemory::returnPooledVector(cellIsActiveOrHaloFlags);
        scratchMemory::returnPooledVector(activeAndHaloCellIndices);
        scratchMemory::returnPooledVector(activeEdgeIndices);
    }
};

} // namespace derivean::simulation::columnMantle
