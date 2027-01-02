#pragma once

#include "planet-columns/schema/SurfaceFluidAndSoluteExchange.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Reusable sparse Jacobi crustal differentiation scratch buffers shared across advection substeps.
struct CrustalDifferentiationWorkspace {
    static constexpr std::uint8_t activityRidgeBit = 1U << 0U;
    static constexpr std::uint8_t activitySubductionBit = 1U << 1U;
    static constexpr std::uint8_t activityArcheanTtgBit = 1U << 2U;
    static constexpr std::uint8_t activityDecompressionMeltBit = 1U << 3U;
    static constexpr std::uint8_t activityDelaminationBit = 1U << 4U;
    static constexpr std::size_t maximumOverridingArcTargetsPerTrench = 12U;

    std::vector<double> baseBasaltDelta;
    std::vector<double> baseFelsicDelta;
    std::vector<double> baseMantleDelta;
    std::vector<double> baseCrustEnergyDelta;
    std::vector<double> baseMantleEnergyDelta;
    std::vector<double> cellFreshRidgeFraction;
    std::vector<double> cellRidgeEmplacedMass;
    std::vector<double> cellDecompressionMeltMass;
    std::vector<double> cellArcheanTtgMass;
    std::vector<double> cellArcheanTtgMeltedBasaltMass;
    std::vector<double> cellLocalRecycledBasaltMass;
    std::vector<double> cellLocalRecycledFelsicMass;
    std::vector<double> cellLocalSubductedIronFraction;
    std::vector<double> cellDelaminatedBasaltMass;
    std::vector<double> cellDelaminatedSurfaceIronMass;
    std::vector<double> cellSegregatedCoreIronEnergy;
    std::vector<double> cellDelaminatedLithosphereMeters;
    std::vector<double> cellSubductionFelsicRecycleFraction;
    std::vector<double> cellSurfaceRecycleFraction;
    std::vector<double> cellLocalSubductionVolatileRecycleFraction;
    std::vector<double> cellArcFelsicMass;
    std::vector<double> cellLocalArcFelsicMass;
    std::vector<double> cellSelfArcCeilingMeters;
    std::vector<double> cellCrustSpecificEnergy;
    std::vector<double> cellMantleSpecificEnergy;
    std::vector<double> cellTotalIncomingArcRawMass;
    std::vector<double> cellIncomingArcLimiter;
    std::vector<double> cellIncomingArcMass;
    std::vector<std::uint8_t> cellArcTargetCount;
    std::vector<std::array<std::uint32_t, maximumOverridingArcTargetsPerTrench>> cellArcTargetCells;
    std::vector<std::array<double, maximumOverridingArcTargetsPerTrench>> cellArcRawShares;
    std::vector<std::uint8_t> cellBaseActivityFlags; // Bitmask of activity*Bit flags
    std::vector<std::uint8_t> cellHasOverridingArc;  // 0 = none, 1 = distributes positive overriding arc flux
    std::vector<std::uint8_t> chunkHasActiveArc;
    std::vector<double> chunkRidgeEmplaced;
    std::vector<double> chunkDecompressionMeltEmplaced;
    std::vector<double> chunkMeanMantleWeightedTemperature;
    std::vector<double> chunkMeanMantleShiftedSquaredTemperature;
    std::vector<double> chunkMeanMantleSolidAngle;
    std::vector<double> chunkMeanSurfaceWeightedTemperature;
    std::vector<double> chunkSpatialWaterMass;
    std::vector<double> chunkAmbientReferenceWeightedTemperature;
    std::vector<double> chunkAmbientReferenceWeight;
    std::vector<double> chunkBasaltRecycled;
    std::vector<double> chunkEdgeSubductedBasalt;
    std::vector<double> chunkArcProduced;
    std::vector<double> chunkArcheanTtgProduced;
    std::vector<double> chunkOverflowRecycled;
    std::vector<double> chunkBuriedVegetationCarbon;
    std::vector<double> chunkRecycledCarbonateCarbonDioxide;
    std::vector<double> chunkRecycledEvaporiteSalt;
    std::vector<double> chunkRecycledPoreFluid;
    std::vector<planetColumns::SurfaceFluidAndSoluteExchange> chunkRecycledSurfaceExchange;
    std::vector<double> chunkDeltaVolatileEnergy;
    std::vector<double> chunkSegregatedCoreIronMass;
    std::vector<double> chunkSegregatedCoreIronEnergy;

    void resize(std::uint32_t cellCount, std::size_t chunkCount);

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(baseBasaltDelta, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(baseFelsicDelta, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(baseMantleDelta, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(baseCrustEnergyDelta, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(baseMantleEnergyDelta, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellFreshRidgeFraction, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellRidgeEmplacedMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDecompressionMeltMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellArcheanTtgMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellArcheanTtgMeltedBasaltMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellLocalRecycledBasaltMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellLocalRecycledFelsicMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellLocalSubductedIronFraction, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDelaminatedBasaltMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDelaminatedSurfaceIronMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellSegregatedCoreIronEnergy, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDelaminatedLithosphereMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellSubductionFelsicRecycleFraction, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellSurfaceRecycleFraction, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellLocalSubductionVolatileRecycleFraction, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellArcFelsicMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellLocalArcFelsicMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellSelfArcCeilingMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellCrustSpecificEnergy, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellMantleSpecificEnergy, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellTotalIncomingArcRawMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellIncomingArcLimiter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellIncomingArcMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellArcTargetCount, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBaseActivityFlags, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellHasOverridingArc, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(baseBasaltDelta);
        scratchMemory::returnPooledVector(baseFelsicDelta);
        scratchMemory::returnPooledVector(baseMantleDelta);
        scratchMemory::returnPooledVector(baseCrustEnergyDelta);
        scratchMemory::returnPooledVector(baseMantleEnergyDelta);
        scratchMemory::returnPooledVector(cellFreshRidgeFraction);
        scratchMemory::returnPooledVector(cellRidgeEmplacedMass);
        scratchMemory::returnPooledVector(cellDecompressionMeltMass);
        scratchMemory::returnPooledVector(cellArcheanTtgMass);
        scratchMemory::returnPooledVector(cellArcheanTtgMeltedBasaltMass);
        scratchMemory::returnPooledVector(cellLocalRecycledBasaltMass);
        scratchMemory::returnPooledVector(cellLocalRecycledFelsicMass);
        scratchMemory::returnPooledVector(cellLocalSubductedIronFraction);
        scratchMemory::returnPooledVector(cellDelaminatedBasaltMass);
        scratchMemory::returnPooledVector(cellDelaminatedSurfaceIronMass);
        scratchMemory::returnPooledVector(cellSegregatedCoreIronEnergy);
        scratchMemory::returnPooledVector(cellDelaminatedLithosphereMeters);
        scratchMemory::returnPooledVector(cellSubductionFelsicRecycleFraction);
        scratchMemory::returnPooledVector(cellSurfaceRecycleFraction);
        scratchMemory::returnPooledVector(cellLocalSubductionVolatileRecycleFraction);
        scratchMemory::returnPooledVector(cellArcFelsicMass);
        scratchMemory::returnPooledVector(cellLocalArcFelsicMass);
        scratchMemory::returnPooledVector(cellSelfArcCeilingMeters);
        scratchMemory::returnPooledVector(cellCrustSpecificEnergy);
        scratchMemory::returnPooledVector(cellMantleSpecificEnergy);
        scratchMemory::returnPooledVector(cellTotalIncomingArcRawMass);
        scratchMemory::returnPooledVector(cellIncomingArcLimiter);
        scratchMemory::returnPooledVector(cellIncomingArcMass);
        scratchMemory::returnPooledVector(cellArcTargetCount);
        scratchMemory::returnPooledVector(cellBaseActivityFlags);
        scratchMemory::returnPooledVector(cellHasOverridingArc);
    }
};

} // namespace derivean::simulation::columnTectonics
