#pragma once

#include "math/schema/Vector3Double.hpp"
#include "secular-thermal/schema/CompactConvectionEdge.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::secularThermal {

// Reusable per-run scratch buffers eliminating heap allocations across canonical convection substeps.
struct MantleConvectionWorkspace {
    const sphere::VoronoiSphereGrid* preparedGridPointer = nullptr;
    std::size_t preparedCellCount = 0U;
    std::size_t preparedEdgeCount = 0U;
    double preparedPlanetRadiusMeters = 0.0;
    double cachedDiagonalLengthSquared = -1.0;
    bool hasBuiltWeightedOperator = false;
    bool cachedWeightedHasCellMassRatios = false;
    bool cachedWeightedHasEdgeLengthSquared = false;
    double cachedWeightedOperatorLengthSquared = -1.0;
    double maximumDiffusionGeometryFactorPerSquareMeter = 0.0;

    std::vector<CompactConvectionEdge> compactEdges;
    // Fixed 6-slot per-cell gather stencil (slot 5 weight = 0 for the 12 pentagons) eliminating
    // scatter store-to-load stalls in spherical Helmholtz Conjugate Gradient iterations.
    std::vector<std::uint32_t> cellStencilNeighbors;
    std::vector<double> cellStencilEdgeRatios;
    std::vector<double> weightedStencilEdgeRatios;
    std::vector<double> cachedWeightedCellMassRatios;
    std::vector<double> cachedWeightedEdgeOperatorLengthSquared;
    std::vector<double> cellEdgeRatioSums;
    std::vector<double> upperMassRatios;
    std::vector<double> cellLocalFourierNumbers;
    std::vector<double> edgeDiffusionLengthSquaredMetersSquared;
    std::vector<math::Vector3Double> cellTangentVelocitiesScratch;
    std::vector<double> cellHorizontalSpeedsMetersPerSecond;
    std::vector<std::uint32_t> cellComponentIdentifiers;
    std::vector<std::uint32_t> componentBreadthFirstQueue;
    std::vector<std::uint32_t> subComponentIdentifiers;
    std::vector<std::uint32_t> subComponentBreadthFirstQueue;
    std::vector<std::uint32_t> subComponentCellOffsets;
    std::vector<double> subComponentMeanSpecifics;
    std::vector<double> subComponentCapacityAnomalyNormsSquared;
    std::vector<double> subComponentFieldCapacityNormsSquared;
    std::vector<double> blockRightHandSide;
    std::vector<double> scaledHelmholtzRightHandSide;
    std::vector<double> helmholtzDiagonal;
    std::vector<double> helmholtzInverseDiagonal;
    std::vector<double> weightedHelmholtzDiagonal;
    std::vector<double> weightedHelmholtzInverseDiagonal;
    std::vector<double> helmholtzSolution;
    std::vector<double> helmholtzRightHandSide;
    std::vector<double> helmholtzResidual;
    std::vector<double> helmholtzPreconditionedResidual;
    std::vector<double> helmholtzSearchDirection;
    std::vector<double> helmholtzOperatorDirection;

    std::vector<double> upperSpecificEnthalpies;
    std::vector<double> lowerSpecificEnthalpies;
    std::vector<double> upperEnergyDeltasJoules;
    std::vector<double> lowerEnergyDeltasJoules;
    std::vector<double> upperSpecificRadiogenic;
    std::vector<double> lowerSpecificRadiogenic;
    std::vector<double> upperRadiogenicDeltasKilograms;
    std::vector<double> lowerRadiogenicDeltasKilograms;
    std::vector<double> netUpperDivergenceMassRateKilogramsPerSecond;
    std::vector<double> edgeHorizontalVelocitiesMetersPerSecond;
    std::vector<double> cellUpperOutflowMassRateKilogramsPerSecond;
    std::vector<double> cellLowerOutflowMassRateKilogramsPerSecond;
    std::vector<double> transportRollbackUpperEnthalpies;
    std::vector<double> transportRollbackLowerEnthalpies;
    std::vector<double> transportRollbackUpperTemperatures;
    std::vector<double> transportRollbackLowerTemperatures;
    std::vector<double> transportRollbackUpperRadiogenic;
    std::vector<double> transportRollbackLowerRadiogenic;
};

} // namespace derivean::simulation::secularThermal
