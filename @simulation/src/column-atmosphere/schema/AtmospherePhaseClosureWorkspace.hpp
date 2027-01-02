#pragma once

#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cstddef>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {

// Reusable thread-local scratch workspace for coupled atmosphere/surface vapor-phase equilibrium iterations,
// preserving vector capacities across iterations and steps while resetting all state cleanly before each run.
struct AtmospherePhaseClosureWorkspace {
    std::vector<double> condensationWeights;
    std::vector<double> evaporationWeights;
    std::vector<double> closureCondensationWeights;
    std::vector<double> closureEvaporationWeights;
    std::vector<double> withdrawnPerColumn;
    std::vector<double> lostIcePerColumn;
    std::vector<double> localCoolingJoules;
    std::vector<double> bufferWeights;
    std::vector<double> hotVaporizeWeights;
    std::vector<double> hotVaporizeMaximumRemovalKilograms;
    std::vector<double> condensationBasaltWeights;
    std::vector<double> appliedBasaltDelta;
    std::vector<double> localEnthalpy;
    std::vector<double> hotSilicateAreas;
    std::vector<double> hotSilicateInitialTemperatures;
    std::vector<double> hotSilicateBasaltMasses;
    std::vector<double> hotSilicateChunkPressureSums;
    std::vector<double> hotSilicateChunkDerivativeSums;
    std::vector<double> hotSilicateChunkVaporizingBasaltSums;
    double condensationLatentEnergyScaleJoules = 0.0;
    double evaporationLatentEnergyScaleJoules = 0.0;
    double closureCondensationLatentScaleJoules = 0.0;
    double closureEvaporationLatentScaleJoules = 0.0;
    bool hasWaterCondensation = false;
    bool hasWaterEvaporation = false;
    bool hasSilicatePhaseChange = false;
    bool closureHadWaterCondensation = false;
    bool closureHadWaterEvaporation = false;

    void resetForRun() noexcept {
        resetForIteration();
        closureCondensationWeights.clear();
        closureEvaporationWeights.clear();
        closureCondensationLatentScaleJoules = 0.0;
        closureEvaporationLatentScaleJoules = 0.0;
        closureHadWaterCondensation = false;
        closureHadWaterEvaporation = false;
    }

    void resetForIteration() noexcept {
        condensationWeights.clear();
        evaporationWeights.clear();
        condensationLatentEnergyScaleJoules = 0.0;
        evaporationLatentEnergyScaleJoules = 0.0;
        hasWaterCondensation = false;
        hasWaterEvaporation = false;
        hasSilicatePhaseChange = false;
    }

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(condensationWeights, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(evaporationWeights, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(closureCondensationWeights, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(closureEvaporationWeights, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(withdrawnPerColumn, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(lostIcePerColumn, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(localCoolingJoules, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(bufferWeights, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(hotVaporizeWeights, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(hotVaporizeMaximumRemovalKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(condensationBasaltWeights, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(appliedBasaltDelta, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(localEnthalpy, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(hotSilicateAreas, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(hotSilicateInitialTemperatures, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(hotSilicateBasaltMasses, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(condensationWeights);
        scratchMemory::returnPooledVector(evaporationWeights);
        scratchMemory::returnPooledVector(closureCondensationWeights);
        scratchMemory::returnPooledVector(closureEvaporationWeights);
        scratchMemory::returnPooledVector(withdrawnPerColumn);
        scratchMemory::returnPooledVector(lostIcePerColumn);
        scratchMemory::returnPooledVector(localCoolingJoules);
        scratchMemory::returnPooledVector(bufferWeights);
        scratchMemory::returnPooledVector(hotVaporizeWeights);
        scratchMemory::returnPooledVector(hotVaporizeMaximumRemovalKilograms);
        scratchMemory::returnPooledVector(condensationBasaltWeights);
        scratchMemory::returnPooledVector(appliedBasaltDelta);
        scratchMemory::returnPooledVector(localEnthalpy);
        scratchMemory::returnPooledVector(hotSilicateAreas);
        scratchMemory::returnPooledVector(hotSilicateInitialTemperatures);
        scratchMemory::returnPooledVector(hotSilicateBasaltMasses);
    }
};

} // namespace derivean::simulation::columnAtmosphere::detail
