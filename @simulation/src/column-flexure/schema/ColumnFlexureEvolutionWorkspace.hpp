#pragma once

#include "column-flexure/schema/SphericalFlexureWorkspace.hpp"
#include "column-flexure/schema/TrenchFlexuralLoadWorkspace.hpp"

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
