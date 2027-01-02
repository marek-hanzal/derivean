#pragma once

#include "column-flexure/schema/SphericalFlexureWorkspace.hpp"
#include "column-flexure/schema/TrenchFlexuralLoadWorkspace.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFlexure {

struct ColumnFlexureEvolutionWorkspace {
    SphericalFlexureWorkspace solverWorkspace;
    TrenchFlexuralLoadWorkspace trenchLoadWorkspace;
    std::vector<double> phaseFieldDamage;
    std::vector<double> elasticThicknessMeters;
    std::vector<double> baseFlexuralRigidityNewtonMeters;
    std::vector<double> flexuralRigidityNewtonMeters;
    std::vector<double> membraneStiffnessNewtonsPerCubicMeter;
    std::vector<double> submarineFoundationStiffnessNewtonsPerCubicMeter;
    std::vector<double> unrelaxedLoadPascals;
    std::vector<double> airyDownwardDeflectionMeters;
    std::vector<double> nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> trenchDownwardForceNewtons;
    std::vector<double> rightHandSideNewtons;
    std::vector<double> downwardDeflectionMeters;
    std::vector<double> rawFlexuralOffsetMeters;
    std::vector<std::uint8_t> cellHasTrenchLoad;
    std::vector<std::uint8_t> chunkHasTrenchLoad;
    std::vector<std::uint32_t> activeTrenchCells;
    std::vector<std::uint8_t> chunkHasYieldingFlexure;
    std::vector<double> chunkMaximumElasticThickness;
    std::vector<double> chunkWeightedOffsetSums;
    std::vector<double> chunkSolidAngleSums;
    std::vector<double> chunkMinimumDeflection;
    std::vector<double> chunkMaximumDeflection;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(phaseFieldDamage, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(elasticThicknessMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(baseFlexuralRigidityNewtonMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(flexuralRigidityNewtonMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(membraneStiffnessNewtonsPerCubicMeter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(submarineFoundationStiffnessNewtonsPerCubicMeter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(unrelaxedLoadPascals, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(airyDownwardDeflectionMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(trenchDownwardForceNewtons, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(rightHandSideNewtons, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(downwardDeflectionMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(rawFlexuralOffsetMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellHasTrenchLoad, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(solverWorkspace.bendingWeightNewtonsPerMeter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(solverWorkspace.foundationStiffnessNewtonsPerMeter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(solverWorkspace.inverseDiagonal, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(solverWorkspace.residual, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(solverWorkspace.preconditioned, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(solverWorkspace.search, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(solverWorkspace.bendingMoment, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(solverWorkspace.action, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(solverWorkspace.helmholtzIntermediate, minimumColumnCapacity);
        solverWorkspace.helmholtzWorkspace.borrowScratchBuffersFromPool(minimumColumnCapacity, 0U);
        scratchMemory::borrowPooledVector(trenchLoadWorkspace.stencilVisitStamp, minimumColumnCapacity);
        trenchLoadWorkspace.currentStencilVisitStamp = 0U;
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(phaseFieldDamage);
        scratchMemory::returnPooledVector(elasticThicknessMeters);
        scratchMemory::returnPooledVector(baseFlexuralRigidityNewtonMeters);
        scratchMemory::returnPooledVector(flexuralRigidityNewtonMeters);
        scratchMemory::returnPooledVector(membraneStiffnessNewtonsPerCubicMeter);
        scratchMemory::returnPooledVector(submarineFoundationStiffnessNewtonsPerCubicMeter);
        scratchMemory::returnPooledVector(unrelaxedLoadPascals);
        scratchMemory::returnPooledVector(airyDownwardDeflectionMeters);
        scratchMemory::returnPooledVector(nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter);
        scratchMemory::returnPooledVector(trenchDownwardForceNewtons);
        scratchMemory::returnPooledVector(rightHandSideNewtons);
        scratchMemory::returnPooledVector(downwardDeflectionMeters);
        scratchMemory::returnPooledVector(rawFlexuralOffsetMeters);
        scratchMemory::returnPooledVector(cellHasTrenchLoad);
        scratchMemory::returnPooledVector(solverWorkspace.bendingWeightNewtonsPerMeter);
        scratchMemory::returnPooledVector(solverWorkspace.foundationStiffnessNewtonsPerMeter);
        scratchMemory::returnPooledVector(solverWorkspace.inverseDiagonal);
        scratchMemory::returnPooledVector(solverWorkspace.residual);
        scratchMemory::returnPooledVector(solverWorkspace.preconditioned);
        scratchMemory::returnPooledVector(solverWorkspace.search);
        scratchMemory::returnPooledVector(solverWorkspace.bendingMoment);
        scratchMemory::returnPooledVector(solverWorkspace.action);
        scratchMemory::returnPooledVector(solverWorkspace.helmholtzIntermediate);
        solverWorkspace.helmholtzWorkspace.returnScratchBuffersToPool();
        scratchMemory::returnPooledVector(trenchLoadWorkspace.stencilVisitStamp);
        trenchLoadWorkspace.currentStencilVisitStamp = 0U;
    }

    void resize(std::uint32_t cellCount, std::size_t chunkCount) {
        trenchLoadWorkspace.resize(cellCount);
        if (flexuralRigidityNewtonMeters.size() != cellCount) {
            phaseFieldDamage.resize(cellCount);
            elasticThicknessMeters.resize(cellCount);
            baseFlexuralRigidityNewtonMeters.resize(cellCount);
            flexuralRigidityNewtonMeters.resize(cellCount);
            membraneStiffnessNewtonsPerCubicMeter.resize(cellCount);
            submarineFoundationStiffnessNewtonsPerCubicMeter.resize(cellCount);
            unrelaxedLoadPascals.resize(cellCount);
            airyDownwardDeflectionMeters.resize(cellCount);
            nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter.resize(cellCount);
            trenchDownwardForceNewtons.resize(cellCount);
            rightHandSideNewtons.resize(cellCount);
            downwardDeflectionMeters.resize(cellCount);
            rawFlexuralOffsetMeters.resize(cellCount);
            cellHasTrenchLoad.resize(cellCount);
        }
        if (chunkHasTrenchLoad.size() != chunkCount) {
            chunkHasTrenchLoad.resize(chunkCount);
            chunkHasYieldingFlexure.resize(chunkCount);
            chunkMaximumElasticThickness.resize(chunkCount);
            chunkWeightedOffsetSums.resize(chunkCount);
            chunkSolidAngleSums.resize(chunkCount);
            chunkMinimumDeflection.resize(chunkCount);
            chunkMaximumDeflection.resize(chunkCount);
        }
    }
};

} // namespace derivean::simulation::columnFlexure
