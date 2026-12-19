#pragma once

#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/NoNetRotationProjection.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct PlateVelocitySolveOutput {
    std::vector<core::Vector3Double> plateVelocity3dMetersPerSecond;
    std::uint32_t solverIterations = 0U;
    double maximumPlateSpeedMetersPerSecond = 0.0;
};

// Reuses the exact matrix-free 2x2 tangent-block Jacobi-PCG membrane operator from column-fracture to solve the
// thin-viscous-sheet spherical plate velocity balance (England & McKenzie 1982; Tackley 2000):
//   (eta_asth / H_asth) A_i v_i + sum_e (3/2 * eta_eff(D_e) * H_L * L_e / d_e) (v_i.t_ij + v_j.t_ji) t_ij
//       = (eta_asth / H_asth) A_i v_m,i + b_GPE,i + b_slab,i
// Strictly SPD, rigid-rotation invariant on S^2, zero hard regime switches, bitwise 1T == NT deterministic.
[[nodiscard]] inline PlateVelocitySolveOutput solveThinViscousSheetPlateVelocity(
    const planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> slabPullForcesNewtons,
    double durationSeconds = 0.0, core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    // 1. Common-depth Pratt mantle temperature reference for exact positive GPE (Turcotte & Schubert Eq. 6.382 +
    // Artyushkov 1973).
    world::CompensatedSum weightedMantleSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        world::accumulate(weightedMantleSum, solidAngle * columns.mantleTemperatureKelvin[cellIndex]);
        world::accumulate(solidAngleSum, solidAngle);
    }
    const double totalSolidAngle = std::max(world::combined(solidAngleSum), 1.0e-12);
    const double referenceMantleTemperature = world::combined(weightedMantleSum) / totalSolidAngle;

    std::vector<double> columnGpe(cellCount, 0.0);
    std::vector<double> columnGpeStiffness(cellCount, 0.0);
    std::vector<double> cellDragStiffness(cellCount, 0.0);
    std::vector<double> cellSolidFraction(cellCount, 0.0);
    columnFracture::MembraneSolverWorkspace workspace{};
    workspace.initializeGeometry(grid);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidFraction =
            1.0 - columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
        cellSolidFraction[cellIndex] = solidFraction;
        columnGpe[cellIndex] = planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(
            columns, cellIndex, referenceMantleTemperature, true);
        columnGpeStiffness[cellIndex] =
            planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, cellIndex, true);

        const double asthenosphereViscosity =
            columnMantle::computeAsthenosphereViscosityPascalSeconds(columns.mantleTemperatureKelvin[cellIndex]);
        const double dragCoefficient = (asthenosphereViscosity / columnMantle::asthenosphereChannelThicknessMeters) *
                                       grid.cellAreasSquareMeters[cellIndex];
        cellDragStiffness[cellIndex] = dragCoefficient;

        // Warm-start from previous committed plate velocity.
        const auto& east = grid.cellEastTangents[cellIndex];
        const auto& north = grid.cellNorthTangents[cellIndex];
        workspace.displacementMeters[cellIndex] =
            core::addVectors(core::scaleVector(east, columns.plateVelocityEastMetersPerSecond[cellIndex]),
                             core::scaleVector(north, columns.plateVelocityNorthMetersPerSecond[cellIndex]));
    }

    std::vector<double> edgeViscousStiffness(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t first = edge.firstCellIndex;
        const std::uint32_t second = edge.secondCellIndex;
        const double meanSolid = 0.5 * (cellSolidFraction[first] + cellSolidFraction[second]);
        const double meanLithosphere =
            0.5 * (columns.lithosphereThicknessMeters[first] + columns.lithosphereThicknessMeters[second]);
        const double meanKeel =
            0.5 * (columns.cratonicKeelThicknessMeters[first] + columns.cratonicKeelThicknessMeters[second]);
        const double cratonFactor =
            1.0 + cratonicViscosityStiffeningFactor * (meanKeel / (meanKeel + cratonicKeelStiffeningScaleMeters));
        const double intactFraction = std::clamp(1.0 - columns.edgeDamage[edgeIndex], 0.0, 1.0);
        const double faultWeakening =
            intactFraction * intactFraction * (1.0 - fracturedFaultViscosityRatio) + fracturedFaultViscosityRatio;
        const double effectiveViscosity =
            intactLithosphereViscosityPascalSeconds * cratonFactor * faultWeakening * meanSolid;
        // Exact triangular-lattice central-force viscous shear correspondence (8/3 matches effective shear viscosity
        // G_eff = eta_eff on hexagonal Voronoi geometry; Ostoja-Starzewski 2002; England & McKenzie 1982), paired with
        // symmetric positive-definite Kaus, Muhlhaus & May (2010) implicit crustal-GPE stabilization (theta = 0.5).
        const double meanGpeStiffness = 0.5 * (columnGpeStiffness[first] + columnGpeStiffness[second]);
        const double gpeStabilizationViscosityMeters =
            0.5 * std::max(durationSeconds, 0.0) * meanSolid * meanGpeStiffness;
        edgeViscousStiffness[edgeIndex] =
            ((8.0 / 3.0) * effectiveViscosity * meanLithosphere + gpeStabilizationViscosityMeters) *
            (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0));
    }

    // Assemble viscous driving RHS = basal mantle drag + solid-weighted GPE gradient + slab pull.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& east = grid.cellEastTangents[cellIndex];
        const auto& north = grid.cellNorthTangents[cellIndex];
        const core::Vector3Double mantleVelocity =
            core::addVectors(core::scaleVector(east, columns.mantleVelocityEastMetersPerSecond[cellIndex]),
                             core::scaleVector(north, columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
        core::Vector3Double force = core::scaleVector(mantleVelocity, cellDragStiffness[cellIndex]);

        const double solidWeight = cellSolidFraction[cellIndex];
        if (solidWeight > 1.0e-4) {
            const double potentialSelf = columnGpe[cellIndex];
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const bool isFirst = (edge.firstCellIndex == cellIndex);
                const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const double gpePushNewtons =
                    0.5 * solidWeight * (potentialSelf - columnGpe[neighborIndex]) * edge.edgeLengthMeters;
                force = core::addVectors(force, core::scaleVector(tangent, gpePushNewtons));
            }
            force = core::addVectors(force, core::scaleVector(slabPullForcesNewtons[cellIndex], solidWeight));
        }

        const auto& normal = grid.cellDirections[cellIndex];
        workspace.rightHandSideNewtons[cellIndex] =
            core::subtractVectors(force, core::scaleVector(normal, core::computeDotProduct(force, normal)));
    }

    // Balance net global driving torque on the RHS before PCG so asymmetric one-sided slab pull cannot spin the
    // rigid-rotation nullspace of the thin viscous sheet.
    removeNetRigidRotationOnSphere(grid, cellDragStiffness, workspace.rightHandSideNewtons, true);

    const auto report = columnFracture::solveMatrixFreeMembraneEquilibrium(
        grid, cellDragStiffness, edgeViscousStiffness, workspace, maximumPlateVelocitySolverIterations,
        plateVelocitySolverRelativeTolerance, workQueue);

    // Apply numerical CFL overflow guard BEFORE final NNR projection so global zero angular momentum holds strictly.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& velocity = workspace.displacementMeters[cellIndex];
        const double speed = core::computeVectorLength(velocity);
        if (speed > maximumNumericalPlateSpeedMetersPerSecond) {
            velocity = core::scaleVector(velocity, maximumNumericalPlateSpeedMetersPerSecond / speed);
        }
    }

    // Project resolved plate velocities into the exact area-weighted No-Net-Rotation (NNR) frame (Argus & Gordon 1991),
    // preserving every edge strain rate and relative plate velocity to machine precision.
    removeNetRigidRotationOnSphere(grid, grid.cellAreasSquareMeters, workspace.displacementMeters, false);

    PlateVelocitySolveOutput output{};
    output.solverIterations = report.iterations;
    output.plateVelocity3dMetersPerSecond = std::move(workspace.displacementMeters);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double speed = core::computeVectorLength(output.plateVelocity3dMetersPerSecond[cellIndex]);
        output.maximumPlateSpeedMetersPerSecond = std::max(output.maximumPlateSpeedMetersPerSecond, speed);
    }
    return output;
}

} // namespace derivean::simulation::columnTectonics
