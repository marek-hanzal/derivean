// Cohesive parallel AT1 lithospheric membrane fracture & damage cascade owner (~430 lines): computes common-depth Pratt
// GPE and conductive thermal stress driving forces, resolves matrix-free elastic equilibrium and Maxwell viscoelastic
// relaxation, executes local-peak AT1 fracture cascade passes, and applies Zener-pinned thermal damage annealing with
// exact 1T == NT bitwise parity.
#include "column-fracture/fn/EvolveColumnFracture.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture {

std::expected<ColumnFractureStepSummary, std::string> evolveColumnFracture(
    planetColumns::PlanetColumns& columns, std::span<const double> previousBrittleThicknessMeters,
    std::span<const double> previousBrittleStrainIntegralsMeters, const time::PhysicalInterval& interval,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column fracture evolution requires initialized PlanetColumns");
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (previousBrittleThicknessMeters.size() != cellCount ||
        previousBrittleStrainIntegralsMeters.size() != cellCount) {
        return std::unexpected("Column fracture evolution requires matching previous brittle state arrays");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column fracture evolution requires a positive step duration");
    }
    const double endSeconds = interval.beginSeconds.toDouble() + durationSeconds;

    // 1. Compute solid-angle-weighted mean mantle temperature for common-depth Pratt GPE reference.
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    const std::size_t edgeChunkCount =
        planetColumns::computeDeterministicChunkCount(edgeCount, planetColumns::deterministicEdgeChunkSize);
    std::vector<double> chunkWeightedMantle(cellChunkCount, 0.0);
    std::vector<double> chunkSolidAngle(cellChunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localMantle{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localMantle, solidAngle * columns.mantleTemperatureKelvin[cellIndex]);
                world::accumulate(localSolidAngle, solidAngle);
            }
            chunkWeightedMantle[chunkIndex] = world::combined(localMantle);
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
        });
    const double totalSolidAngle = planetColumns::sumDeterministicChunkTotals(chunkSolidAngle);
    const double referenceMantleTemperature =
        totalSolidAngle > 0.0 ? (planetColumns::sumDeterministicChunkTotals(chunkWeightedMantle) / totalSolidAngle)
                              : 1600.0;

    // 2. Evaluate smooth brittle thickness, exact depth-integrated thermal strain, GPE, and dt-free shell foundation.
    std::vector<double> brittleThicknessMeters(cellCount, 0.0);
    std::vector<double> currentBrittleStrainIntegralsMeters(cellCount, 0.0);
    std::vector<double> relaxationTemperaturesKelvin(cellCount, brittleDuctileTransitionTemperatureKelvin);
    std::vector<double> columnCrustThicknessMeters(cellCount, 0.0);
    std::vector<double> columnCrustDensity(cellCount, planetColumns::referenceBasaltDensityKilogramsPerCubicMeter);
    std::vector<double> columnGpePotential(cellCount, 0.0);
    std::vector<double> cellFoundationStiffness(cellCount, 0.0);
    std::vector<double> chunkMaximumBrittle(cellChunkCount, 0.0);

    const double transferLengthMeters =
        std::max(1.0, membraneTransferLengthRadiusFraction * columns.parameters.referenceRadiusMeters);
    const double inverseTransferLengthSquared = 1.0 / (transferLengthMeters * transferLengthMeters);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumBrittle = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double thickness = computeBrittleLithosphereThicknessMeters(
                    columns.lithosphereThicknessMeters[columnIndex], columns.surfaceTemperatureKelvin[columnIndex],
                    columns.mantleTemperatureKelvin[columnIndex], columns.surfaceLiquidFraction[columnIndex]);
                brittleThicknessMeters[columnIndex] = thickness;
                localMaximumBrittle = std::max(localMaximumBrittle, thickness);
                currentBrittleStrainIntegralsMeters[columnIndex] =
                    computeBrittleThermalStrainIntegralMeters(thickness, columns.surfaceTemperatureKelvin[columnIndex]);
                relaxationTemperaturesKelvin[columnIndex] = computeBrittleRelaxationTemperatureKelvin(
                    columns.surfaceTemperatureKelvin[columnIndex], columns.mantleTemperatureKelvin[columnIndex],
                    columns.surfaceLiquidFraction[columnIndex]);

                const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
                const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
                const double crustThickness = basaltThickness + felsicThickness;
                columnCrustThicknessMeters[columnIndex] = crustThickness;
                if (crustThickness > 0.0) {
                    const double crustMass =
                        columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex];
                    const double area = grid.cellAreasSquareMeters[columnIndex];
                    columnCrustDensity[columnIndex] = area > 0.0
                                                          ? (crustMass / (crustThickness * area))
                                                          : planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
                }

                columnGpePotential[columnIndex] = planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(
                    columns, columnIndex, referenceMantleTemperature);
                // dt-independent spherical-shell membrane foundation stiffness k_shell * A = (E * H_b / l_shell^2) * A.
                cellFoundationStiffness[columnIndex] = lithosphereYoungModulusPascals * std::max(thickness, 1.0) *
                                                       inverseTransferLengthSquared *
                                                       grid.cellAreasSquareMeters[columnIndex];
            }
            chunkMaximumBrittle[chunkIndex] = localMaximumBrittle;
        });
    double maximumBrittleThickness = 0.0;
    for (const double value : chunkMaximumBrittle) {
        maximumBrittleThickness = std::max(maximumBrittleThickness, value);
    }

    if (!(maximumBrittleThickness > 1.0)) {
        std::fill(columns.edgeElasticStrain.begin(), columns.edgeElasticStrain.end(), 0.0);
        std::fill(columns.edgeDamage.begin(), columns.edgeDamage.end(), 0.0);
        std::fill(columns.edgeFractureTimeSeconds.begin(), columns.edgeFractureTimeSeconds.end(), -1.0);
        std::fill(columns.tectonicStressPascals.begin(), columns.tectonicStressPascals.end(), 0.0);
        std::fill(columns.strainRatePerSecond.begin(), columns.strainRatePerSecond.end(), 0.0);
        std::fill(columns.brittleDamage.begin(), columns.brittleDamage.end(), 0.0);
        return ColumnFractureStepSummary{};
    }

    // 3. Smooth dt-independent Maxwell exponential integration of thermal eigenstrain & Zener-pinned damage annealing.
    std::vector<double> edgeBrittleThickness(edgeCount, 0.0);
    std::vector<double> edgeYieldStrengthPascals(edgeCount, 0.0);
    std::vector<double> edgeInitialDamage(columns.edgeDamage);
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;
                const double thickness = 0.5 * (brittleThicknessMeters[first] + brittleThicknessMeters[second]);
                edgeBrittleThickness[edgeIndex] = thickness;

                const double meanRelaxationTemperature =
                    0.5 * (relaxationTemperaturesKelvin[first] + relaxationTemperaturesKelvin[second]);
                const double maxwellSeconds = computeMaxwellRelaxationSeconds(meanRelaxationTemperature);
                const double dimensionlessMaxwell = durationSeconds / std::max(maxwellSeconds, 1.0);
                const double relaxationDecay = std::exp(-dimensionlessMaxwell);
                const double phiOne = evaluateExponentialIntegratorPhiOne(dimensionlessMaxwell);

                // Exact telescoping depth-integrated thermal strain increment (smoothly reversible on warming or
                // thinning).
                const double previousEdgeThickness =
                    0.5 * (previousBrittleThicknessMeters[first] + previousBrittleThicknessMeters[second]);
                const double deltaStrainIntegral =
                    0.5 *
                    ((currentBrittleStrainIntegralsMeters[first] - previousBrittleStrainIntegralsMeters[first]) +
                     (currentBrittleStrainIntegralsMeters[second] - previousBrittleStrainIntegralsMeters[second]));
                const double previousIntegral = columns.edgeElasticStrain[edgeIndex] * previousEdgeThickness;
                const double nextIntegral = previousIntegral * relaxationDecay + deltaStrainIntegral * phiOne;
                columns.edgeElasticStrain[edgeIndex] = thickness > 1.0 ? (nextIntegral / thickness) : 0.0;

                // Thermal damage annealing is integrated simultaneously with active-boundary viscous dissipation inside
                // column-tectonics (UpdatePlateBoundaryDamage.hpp) so coarse steps never pre-heal active faults before
                // solving plate velocities.
                const double meanMantleTemperature =
                    0.5 * (columns.mantleTemperatureKelvin[first] + columns.mantleTemperatureKelvin[second]);

                const double edgeCrustThickness =
                    0.5 * (columnCrustThicknessMeters[first] + columnCrustThicknessMeters[second]);
                const double edgeCrustDensity = 0.5 * (columnCrustDensity[first] + columnCrustDensity[second]);
                const double baseByerleeStrength = computeLayeredByerleeNormalFaultStrengthPascals(
                    thickness, edgeCrustThickness, edgeCrustDensity, gravity);

                // Smooth Lenardic, Moresi & Muhlhaus (2003) cratonic interior brittle-yield strengthening.
                const double interiorKeel =
                    std::min(columns.cratonicKeelThicknessMeters[first], columns.cratonicKeelThicknessMeters[second]);
                const double cratonStrengthBonus = 1.5 * (interiorKeel / (interiorKeel + 40'000.0));
                const double plumeExcessKelvin = std::max(0.0, meanMantleTemperature - referenceMantleTemperature);
                const double thermalWeakening = 1.0 / (1.0 + (plumeExcessKelvin / 80.0) * (plumeExcessKelvin / 80.0));
                const double cratonStrengthMultiplier = 1.0 + cratonStrengthBonus * thermalWeakening;
                edgeYieldStrengthPascals[edgeIndex] =
                    baseByerleeStrength * cratonStrengthMultiplier * columns.edgeStrengthFactor[edgeIndex];
            }
        });

    // 4. Staggered elastic-brittle fracture cascade with Bourdin-Francfort-Marigo undamaged driving stress.
    MembraneSolverWorkspace workspace{};
    workspace.initializeGeometry(grid);
    std::vector<double> edgeSpringStiffness(edgeCount, 0.0);
    std::vector<double> edgeUndamagedStressPascals(edgeCount, 0.0);
    std::vector<double> edgeMacroscopicStressPascals(edgeCount, 0.0);
    std::vector<double> edgeOpeningStrain(edgeCount, 0.0);
    std::vector<double> edgeDrivingScore(edgeCount, 0.0);
    std::vector<std::vector<std::pair<double, std::size_t>>> chunkFailingEdges(edgeChunkCount);
    std::vector<double> chunkMaximumDrivingRatio(edgeChunkCount, 0.0);
    std::vector<std::pair<double, std::size_t>> failingEdges;
    failingEdges.reserve(edgeCount / 8U);

    // 1D crack-front scaling: proportional to sqrt(edgeCount) (~1/dx), resolution-consistent across L1..L7.
    const std::size_t maximumEdgesPerPass =
        std::max<std::size_t>(1U, static_cast<std::size_t>(std::ceil(oneDimensionalCrackBatchFactor *
                                                                     std::sqrt(static_cast<double>(edgeCount)))));
    const std::uint32_t effectiveMaximumIterations =
        std::max(maximumMembraneSolverIterations,
                 static_cast<std::uint32_t>(std::ceil(1.5 * std::sqrt(static_cast<double>(cellCount)))));

    ColumnFractureStepSummary summary{};
    for (std::uint32_t cascadePass = 0U; cascadePass < maximumFractureCascadePasses; ++cascadePass) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column fracture evolution cancelled");
        }
        summary.cascadePassesExecuted = cascadePass + 1U;

        planetColumns::dispatchDeterministicChunks(
            edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = grid.edges[edgeIndex];
                    const double stiffnessFactor = computeDegradedStiffnessFactor(columns.edgeDamage[edgeIndex]);
                    edgeSpringStiffness[edgeIndex] = biaxialMembraneFactor * stiffnessFactor *
                                                     lithosphereYoungModulusPascals * edgeBrittleThickness[edgeIndex] *
                                                     (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0));
                }
            });

        // Exact variational driving forces: thermoelastic pre-strain + outward GPE gradient (U_self - U_neighbor).
        detail::dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    core::Vector3Double force{};
                    const double potentialSelf = columnGpePotential[cellIndex];
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        const auto& edge = grid.edges[edgeIndex];
                        const bool isFirst = (edge.firstCellIndex == cellIndex);
                        const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                        const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;

                        const double thermalPullNewtons = edgeSpringStiffness[edgeIndex] * edge.centerDistanceMeters *
                                                          columns.edgeElasticStrain[edgeIndex];
                        const double gpePushNewtons =
                            0.5 * (potentialSelf - columnGpePotential[neighborIndex]) * edge.edgeLengthMeters;
                        force =
                            core::addVectors(force, core::scaleVector(tangent, thermalPullNewtons + gpePushNewtons));
                    }
                    // Include basal mantle convective shear traction from column-mantle so rising plumes stress and
                    // rift overlying lithosphere cleanly through the position/time interface.
                    const double area = grid.cellAreasSquareMeters[cellIndex];
                    const double tractionEast = columns.basalTractionEastPascals[cellIndex] * area;
                    const double tractionNorth = columns.basalTractionNorthPascals[cellIndex] * area;
                    force = core::addVectors(
                        force, core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex], tractionEast),
                                                core::scaleVector(grid.cellNorthTangents[cellIndex], tractionNorth)));
                    const auto& normal = grid.cellDirections[cellIndex];
                    const double normalProjection = core::computeDotProduct(force, normal);
                    workspace.rightHandSideNewtons[cellIndex] =
                        core::subtractVectors(force, core::scaleVector(normal, normalProjection));
                }
            });

        const double solveTolerance = (cascadePass + 1U == maximumFractureCascadePasses)
                                          ? membraneSolverFinalTolerance
                                          : membraneSolverCascadeTolerance;
        const auto solveReport =
            solveMatrixFreeMembraneEquilibrium(grid, cellFoundationStiffness, edgeSpringStiffness, workspace,
                                               effectiveMaximumIterations, solveTolerance, workQueue);
        summary.totalLinearSolverIterations += solveReport.iterations;

        // Evaluate exact variational AT1 phase-field fracture driving force (Pham, Amor, Marigo & Maurini 2011;
        // Bourdin, Francfort & Marigo 2008).
        planetColumns::dispatchDeterministicChunks(
            edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                auto& localFailing = chunkFailingEdges[chunkIndex];
                localFailing.clear();
                double localMaximumDriving = 0.0;
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = grid.edges[edgeIndex];
                    const double openingMeters =
                        computeEdgeNormalOpeningMeters(edge, workspace.displacementMeters[edge.firstCellIndex],
                                                       workspace.displacementMeters[edge.secondCellIndex]);
                    const double openingStrain = openingMeters / std::max(edge.centerDistanceMeters, 1.0);
                    edgeOpeningStrain[edgeIndex] = openingStrain;

                    const double totalStrain = openingStrain + columns.edgeElasticStrain[edgeIndex];
                    const double undamagedStress = biaxialMembraneFactor * lithosphereYoungModulusPascals * totalStrain;
                    const double stiffnessFactor = computeDegradedStiffnessFactor(columns.edgeDamage[edgeIndex]);
                    edgeUndamagedStressPascals[edgeIndex] = undamagedStress;
                    edgeMacroscopicStressPascals[edgeIndex] = stiffnessFactor * undamagedStress;
                    edgeDrivingScore[edgeIndex] = 0.0;

                    const double yieldStrength = edgeYieldStrengthPascals[edgeIndex];
                    const double currentDamage = columns.edgeDamage[edgeIndex];
                    if (currentDamage < maximumDamageValue - 1.0e-3 && edgeBrittleThickness[edgeIndex] > 1.0 &&
                        yieldStrength > 1.0 && undamagedStress > yieldStrength) {
                        const double stressRatio = undamagedStress / yieldStrength;
                        const double variationalDrivingRatio = (1.0 - currentDamage) * stressRatio * stressRatio;
                        if (variationalDrivingRatio > 1.0 + 1.0e-4) {
                            const double equilibriumDamage =
                                std::clamp(1.0 - 1.0 / (stressRatio * stressRatio), 0.0, maximumDamageValue);
                            if (equilibriumDamage > currentDamage + 1.0e-4) {
                                edgeDrivingScore[edgeIndex] = variationalDrivingRatio;
                                localMaximumDriving = std::max(localMaximumDriving, variationalDrivingRatio);
                                localFailing.emplace_back(variationalDrivingRatio, edgeIndex);
                            }
                        }
                    }
                }
                chunkMaximumDrivingRatio[chunkIndex] = localMaximumDriving;
            });

        failingEdges.clear();
        double maximumDrivingRatio = 0.0;
        for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
            maximumDrivingRatio = std::max(maximumDrivingRatio, chunkMaximumDrivingRatio[chunkIndex]);
            const auto& localFailing = chunkFailingEdges[chunkIndex];
            failingEdges.insert(failingEdges.end(), localFailing.begin(), localFailing.end());
        }

        if (failingEdges.empty()) {
            break;
        }

        // Uniform failure check preserves exact spherical symmetry on Seed 0; on heterogeneous planets, local
        // neighborhood peak localization prevents one sharp 1/sqrt(dx) crack tip from starving distant hemispheres.
        const double thresholdRatio = std::max(1.0, fractureLocalizationBandFraction * maximumDrivingRatio);
        const bool allWithinLocalizationBand =
            std::all_of(failingEdges.begin(), failingEdges.end(), [thresholdRatio](const auto& item) noexcept {
                return item.first >= thresholdRatio;
            });

        if (!allWithinLocalizationBand) {
            std::ranges::sort(failingEdges, [](const auto& left, const auto& right) noexcept {
                if (left.first != right.first) {
                    return left.first > right.first;
                }
                return left.second < right.second;
            });
        }

        const auto isLocalDrivingPeak = [&](std::size_t candidateEdge, double candidateScore) noexcept {
            const auto& edge = grid.edges[candidateEdge];
            const std::array<std::uint32_t, 2U> endpoints{edge.firstCellIndex, edge.secondCellIndex};
            for (const std::uint32_t cellIndex : endpoints) {
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::size_t adjacentEdge = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    if (adjacentEdge == candidateEdge) {
                        continue;
                    }
                    if (edgeDrivingScore[adjacentEdge] > candidateScore + 1.0e-12) {
                        return false;
                    }
                }
            }
            return true;
        };

        std::size_t appliedFailures = 0U;
        for (const auto& [drivingRatio, edgeIndex] : failingEdges) {
            if (!allWithinLocalizationBand && appliedFailures >= maximumEdgesPerPass) {
                break;
            }
            if (!allWithinLocalizationBand && !isLocalDrivingPeak(edgeIndex, drivingRatio)) {
                continue;
            }
            const double previousDamage = columns.edgeDamage[edgeIndex];
            const double stressRatio = edgeUndamagedStressPascals[edgeIndex] / edgeYieldStrengthPascals[edgeIndex];
            const double equilibriumDamage =
                std::clamp(1.0 - 1.0 / (stressRatio * stressRatio), previousDamage, maximumDamageValue);
            if (equilibriumDamage > previousDamage + 1.0e-5) {
                columns.edgeDamage[edgeIndex] = equilibriumDamage;
                if (columns.edgeFractureTimeSeconds[edgeIndex] < 0.0 && equilibriumDamage >= 0.50) {
                    columns.edgeFractureTimeSeconds[edgeIndex] = endSeconds;
                    ++summary.newlyFracturedEdgeCount;
                }
                ++appliedFailures;
            }
        }
        if (appliedFailures == 0U) {
            break;
        }
    }

    // 5. Project macroscopic stress, damage, and active strain rate (damage change + fault opening) onto columns.
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        if (columns.edgeDamage[edgeIndex] >= 0.10) {
            ++summary.activeDamagedEdgeCount;
        }
        summary.maximumEdgeDamage = std::max(summary.maximumEdgeDamage, columns.edgeDamage[edgeIndex]);
        summary.maximumTensileStressPascals =
            std::max(summary.maximumTensileStressPascals, edgeMacroscopicStressPascals[edgeIndex]);
    }

    detail::dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            double peakStress = 0.0;
            double peakDamage = 0.0;
            double peakInelasticStrain = 0.0;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                peakStress = std::max(peakStress, std::abs(edgeMacroscopicStressPascals[edgeIndex]));
                peakDamage = std::max(peakDamage, columns.edgeDamage[edgeIndex]);
                const double damageDelta = std::max(0.0, columns.edgeDamage[edgeIndex] - edgeInitialDamage[edgeIndex]);
                const double incrementalRelease =
                    damageDelta *
                    std::max(0.0, std::max(edgeOpeningStrain[edgeIndex], columns.edgeElasticStrain[edgeIndex]));
                peakInelasticStrain = std::max(peakInelasticStrain, incrementalRelease);
            }
            columns.tectonicStressPascals[cellIndex] = peakStress;
            columns.brittleDamage[cellIndex] = peakDamage;
            columns.strainRatePerSecond[cellIndex] = peakInelasticStrain / durationSeconds;
        }
    });
    for (const double strainRate : columns.strainRatePerSecond) {
        summary.maximumStrainRatePerSecond = std::max(summary.maximumStrainRatePerSecond, strainRate);
    }
    return summary;
}

} // namespace derivean::simulation::columnFracture
