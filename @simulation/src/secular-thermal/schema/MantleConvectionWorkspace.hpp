#pragma once

#include "secular-thermal/schema/CompactConvectionEdge.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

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
    double maximumDiffusionGeometryFactorPerSquareMeter = 0.0;

    std::vector<CompactConvectionEdge> compactEdges;
    // Fixed 6-slot per-cell gather stencil (slot 5 weight = 0 for the 12 pentagons) eliminating
    // scatter store-to-load stalls in spherical Helmholtz Conjugate Gradient iterations.
    std::vector<std::uint32_t> cellStencilNeighbors;
    std::vector<double> cellStencilEdgeRatios;
    std::vector<double> cellEdgeRatioSums;
    std::vector<double> helmholtzDiagonal;
    std::vector<double> helmholtzInverseDiagonal;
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
    std::vector<double> netUpperOutflowFluxPerDepthSquareMetersPerSecond;
    std::vector<double> edgeHorizontalVelocitiesMetersPerSecond;
    std::vector<double> cellOutflowUpperFluxPerDepthSquareMetersPerSecond;
    std::vector<double> cellOutflowLowerFluxPerDepthSquareMetersPerSecond;
};

} // namespace derivean::simulation::secularThermal
