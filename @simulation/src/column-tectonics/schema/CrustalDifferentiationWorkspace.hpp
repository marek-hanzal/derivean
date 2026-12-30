#pragma once

#include "planet-columns/schema/SurfaceFluidAndSoluteExchange.hpp"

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
};

} // namespace derivean::simulation::columnTectonics
