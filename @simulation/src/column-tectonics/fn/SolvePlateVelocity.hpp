#pragma once

#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/NoNetRotationProjection.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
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
//   (eta_asth / H_asth) A_i v_i + sum_e (8/3 * eta_eff(D_e) * H_L * L_e / d_e) (v_i.t_ij + v_j.t_ji) t_ij
//       = (eta_asth / H_asth) A_i v_m,i + b_GPE,i + b_slab,i
// Strictly SPD, rigid-rotation invariant on S^2, zero hard regime switches, bitwise 1T == NT deterministic.
[[nodiscard]] inline PlateVelocitySolveOutput solveThinViscousSheetPlateVelocity(
    const planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> slabPullForcesNewtons,
    double durationSeconds = 0.0, core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);

    // 1. Common-depth Pratt mantle temperature reference for exact positive GPE (Turcotte & Schubert Eq. 6.382).
    const double referenceMantleTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.mantleTemperatureKelvin, 1600.0, workQueue);

    std::vector<double> columnGpe(cellCount, 0.0);
    std::vector<double> columnGpeStiffness(cellCount, 0.0);
    std::vector<double> cellDragStiffness(cellCount, 0.0);
    std::vector<double> cellSolidFraction(cellCount, 0.0);
    columnFracture::MembraneSolverWorkspace workspace{};
    workspace.initializeGeometry(grid);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double solidFraction =
                    1.0 - columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[columnIndex]);
                cellSolidFraction[columnIndex] = solidFraction;
                columnGpe[columnIndex] = planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(
                    columns, columnIndex, referenceMantleTemperature, true);
                columnGpeStiffness[columnIndex] =
                    planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, columnIndex, true);

                const double asthenosphereViscosity = columnMantle::computeAsthenosphereViscosityPascalSeconds(
                    columns.mantleTemperatureKelvin[columnIndex]);
                cellDragStiffness[columnIndex] =
                    (asthenosphereViscosity / columnMantle::asthenosphereChannelThicknessMeters) *
                    grid.cellAreasSquareMeters[columnIndex];

                const auto& east = grid.cellEastTangents[columnIndex];
                const auto& north = grid.cellNorthTangents[columnIndex];
                workspace.displacementMeters[columnIndex] =
                    core::addVectors(core::scaleVector(east, columns.plateVelocityEastMetersPerSecond[columnIndex]),
                                     core::scaleVector(north, columns.plateVelocityNorthMetersPerSecond[columnIndex]));
            }
        });

    std::vector<double> edgeViscousStiffness(edgeCount, 0.0);
    // Cap Kaus, Muhlhaus & May (2010) implicit crustal-GPE stabilization timescale to the physical advection substep
    // scale (1 Myr) and attenuate basalt-only stabilization across fractured subducting trenches so plate velocity is
    // strictly dt-invariant between 1 Myr/step and coarse multi-Myr steps without gluing active subduction zones shut.
    constexpr double maximumGpeStabilizationStepSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const double stabilizationDurationSeconds = std::clamp(durationSeconds, 0.0, maximumGpeStabilizationStepSeconds);
    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;
                const double meanSolid = 0.5 * (cellSolidFraction[first] + cellSolidFraction[second]);
                const double meanLithosphere =
                    0.5 * (columns.lithosphereThicknessMeters[first] + columns.lithosphereThicknessMeters[second]);
                const double meanKeel =
                    0.5 * (columns.cratonicKeelThicknessMeters[first] + columns.cratonicKeelThicknessMeters[second]);
                const double meanFelsic =
                    0.5 * (columns.felsicThicknessMeters[first] + columns.felsicThicknessMeters[second]);
                // Young 5-15 km island arcs stay deformable so convergent collisions thicken them into 25-40 km
                // continents, while mature cratonic shields (H_f >= 25 km or H_keel >= 80 km) stiffen to 12-18x
                // oceanic viscosity (Lenardic, Moresi & Muhlhaus 2003) and drift rigidly without hurricane swirling.
                const double keelRatio = meanKeel / cratonicKeelStiffeningScaleMeters;
                const double keelStiffnessFraction = (keelRatio * keelRatio) / (1.0 + keelRatio * keelRatio);
                const double felsicRatio = meanFelsic / cratonicFelsicStiffeningScaleMeters;
                const double felsicFourth = (felsicRatio * felsicRatio) * (felsicRatio * felsicRatio);
                const double felsicStiffnessFraction = felsicFourth / (1.0 + felsicFourth);
                const double continentalRigidityFraction = std::max(keelStiffnessFraction, felsicStiffnessFraction);
                const double cratonFactor = 1.0 + cratonicViscosityStiffeningFactor * continentalRigidityFraction;
                const double intactFraction = std::clamp(1.0 - columns.edgeDamage[edgeIndex], 0.0, 1.0);
                const double edgeFaultRatio = computeEdgeFaultViscosityRatio(edge.centerDistanceMeters);
                const double faultWeakening = intactFraction * intactFraction * (1.0 - edgeFaultRatio) + edgeFaultRatio;
                const double effectiveViscosity =
                    intactLithosphereViscosityPascalSeconds * cratonFactor * faultWeakening * meanSolid;
                // Exact triangular-lattice shear correspondence (8/3; Ostoja-Starzewski 2002; England & McKenzie 1982)
                // paired with SPD Kaus, Muhlhaus & May (2010) implicit crustal-GPE stabilization (theta = 0.5).
                const double meanGpeStiffness = 0.5 * (columnGpeStiffness[first] + columnGpeStiffness[second]);
                const double continentalOrogenWeight = meanFelsic / (meanFelsic + 8'000.0);
                const double stabilizationGate = std::max(intactFraction * intactFraction, continentalOrogenWeight);
                const double gpeStabilizationViscosityMeters =
                    0.5 * stabilizationDurationSeconds * meanSolid * stabilizationGate * meanGpeStiffness;
                edgeViscousStiffness[edgeIndex] =
                    ((8.0 / 3.0) * effectiveViscosity * meanLithosphere + gpeStabilizationViscosityMeters) *
                    (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0));
            }
        });

    // Assemble viscous driving right-hand side = basal mantle drag + solid-weighted GPE gradient + slab pull.
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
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
        });

    // Balance net global driving torque on the RHS before PCG so asymmetric one-sided slab pull cannot spin S^2.
    removeNetRigidRotationOnSphere(grid, cellDragStiffness, workspace.rightHandSideNewtons, true, workQueue);

    // Scale PCG iteration cap with sqrt(cellCount) (~1/dx) so elliptic convergence stays uniform across L4..L7.
    const std::uint32_t effectiveMaximumIterations =
        std::max(maximumPlateVelocitySolverIterations,
                 static_cast<std::uint32_t>(std::ceil(2.0 * std::sqrt(static_cast<double>(cellCount)))));
    const auto report = columnFracture::solveMatrixFreeMembraneEquilibrium(
        grid, cellDragStiffness, edgeViscousStiffness, workspace, effectiveMaximumIterations,
        plateVelocitySolverRelativeTolerance, workQueue);

    // Apply numerical CFL overflow guard BEFORE final NNR projection so global zero angular momentum holds strictly.
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                auto& velocity = workspace.displacementMeters[cellIndex];
                const double speed = core::computeVectorLength(velocity);
                if (speed > maximumNumericalPlateSpeedMetersPerSecond) {
                    velocity = core::scaleVector(velocity, maximumNumericalPlateSpeedMetersPerSecond / speed);
                }
            }
        });

    // Project resolved plate velocities into exact area-weighted No-Net-Rotation (NNR) frame (Argus & Gordon 1991).
    removeNetRigidRotationOnSphere(grid, grid.cellAreasSquareMeters, workspace.displacementMeters, false, workQueue);

    std::vector<double> chunkMaximumSpeed(cellChunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumSpeed = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                localMaximumSpeed =
                    std::max(localMaximumSpeed, core::computeVectorLength(workspace.displacementMeters[cellIndex]));
            }
            chunkMaximumSpeed[chunkIndex] = localMaximumSpeed;
        });

    PlateVelocitySolveOutput output{};
    output.solverIterations = report.iterations;
    output.plateVelocity3dMetersPerSecond = std::move(workspace.displacementMeters);
    for (const double speed : chunkMaximumSpeed) {
        output.maximumPlateSpeedMetersPerSecond = std::max(output.maximumPlateSpeedMetersPerSecond, speed);
    }
    return output;
}

} // namespace derivean::simulation::columnTectonics
