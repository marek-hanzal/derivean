#include "column-fracture/fn/EvolveColumnFracture.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture {
namespace {

[[nodiscard]] double computeColumnGravitationalPotentialEnergyNewtonsPerMeter(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex) noexcept {
    // Turcotte & Schubert (2014) Eq. 6.322 depth-integrated thermal buoyancy potential:
    //   Phi_GPE = 0.5 * delta_rho_th * g * H_lith^2,  delta_rho_th = 0.5 * rho_m * alpha_V * (T_m - T_surf).
    const double temperatureContrast =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double thermalDensityExcess = 0.5 * planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
                                        planetColumns::mantleThermalExpansionCoefficientPerKelvin * temperatureContrast;
    const double thickness = columns.lithosphereThicknessMeters[columnIndex];
    return 0.5 * thermalDensityExcess * columns.parameters.surfaceGravityMetersPerSecondSquared * thickness * thickness;
}

} // namespace

std::expected<ColumnFractureStepSummary, std::string> evolveColumnFracture(
    planetColumns::PlanetColumns& columns, std::span<const double> previousBrittleTemperaturesKelvin,
    const time::PhysicalInterval& interval, std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column fracture evolution requires initialized PlanetColumns");
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (previousBrittleTemperaturesKelvin.size() != cellCount) {
        return std::unexpected("Column fracture evolution requires matching previous brittle temperature array");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column fracture evolution requires a positive step duration");
    }
    const double endSeconds = interval.beginSeconds.toDouble() + durationSeconds;

    // 1. Compute per-column brittle elastic thickness, effective brittle temperature, GPE potential, and basal drag.
    std::vector<double> brittleThicknessMeters(cellCount, 0.0);
    std::vector<double> currentBrittleTemperaturesKelvin(cellCount, brittleDuctileTransitionTemperatureKelvin);
    std::vector<double> columnGpePotential(cellCount, 0.0);
    std::vector<double> cellBasalStiffness(cellCount, 0.0);
    const double effectiveBasalDuration = std::max(durationSeconds, minimumEffectiveBasalStepSeconds);
    const double basalDragPerArea =
        referenceAsthenosphereViscosityPascalSeconds / (asthenosphereChannelThicknessMeters * effectiveBasalDuration);

    bool anyBrittleLithosphere = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double thickness = computeBrittleLithosphereThicknessMeters(
            columns.lithosphereThicknessMeters[cellIndex], columns.surfaceTemperatureKelvin[cellIndex],
            columns.mantleTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex]);
        brittleThicknessMeters[cellIndex] = thickness;
        currentBrittleTemperaturesKelvin[cellIndex] = computeEffectiveBrittleTemperatureKelvin(
            columns.surfaceTemperatureKelvin[cellIndex], columns.crustTemperatureKelvin[cellIndex],
            columns.surfaceLiquidFraction[cellIndex]);
        columnGpePotential[cellIndex] = computeColumnGravitationalPotentialEnergyNewtonsPerMeter(columns, cellIndex);
        cellBasalStiffness[cellIndex] = basalDragPerArea * grid.cellAreasSquareMeters[cellIndex];
        anyBrittleLithosphere = anyBrittleLithosphere || (thickness > 100.0);
    }

    if (!anyBrittleLithosphere) {
        std::fill(columns.edgeElasticStrain.begin(), columns.edgeElasticStrain.end(), 0.0);
        std::fill(columns.edgeDamage.begin(), columns.edgeDamage.end(), 0.0);
        std::fill(columns.edgeFractureTimeSeconds.begin(), columns.edgeFractureTimeSeconds.end(), -1.0);
        std::fill(columns.tectonicStressPascals.begin(), columns.tectonicStressPascals.end(), 0.0);
        std::fill(columns.strainRatePerSecond.begin(), columns.strainRatePerSecond.end(), 0.0);
        std::fill(columns.brittleDamage.begin(), columns.brittleDamage.end(), 0.0);
        return ColumnFractureStepSummary{};
    }

    // 2. Update edge thermal contraction eigenstrain, Maxwell viscoelastic relaxation, and thermal damage annealing.
    std::vector<double> edgeBrittleThickness(edgeCount, 0.0);
    std::vector<double> edgeYieldStrengthPascals(edgeCount, 0.0);
    std::vector<double> edgeInelasticStrainIncrement(edgeCount, 0.0);
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t first = edge.firstCellIndex;
        const std::uint32_t second = edge.secondCellIndex;
        const double thickness = 0.5 * (brittleThicknessMeters[first] + brittleThicknessMeters[second]);
        edgeBrittleThickness[edgeIndex] = thickness;

        if (!(thickness > 100.0)) {
            columns.edgeElasticStrain[edgeIndex] = 0.0;
            columns.edgeDamage[edgeIndex] = 0.0;
            columns.edgeFractureTimeSeconds[edgeIndex] = -1.0;
            continue;
        }

        const double coolingFirst =
            std::max(0.0, previousBrittleTemperaturesKelvin[first] - currentBrittleTemperaturesKelvin[first]);
        const double coolingSecond =
            std::max(0.0, previousBrittleTemperaturesKelvin[second] - currentBrittleTemperaturesKelvin[second]);
        const double meanCoolingKelvin = 0.5 * (coolingFirst + coolingSecond);

        const double meanCrustTemperature =
            0.5 * (columns.crustTemperatureKelvin[first] + columns.crustTemperatureKelvin[second]);
        const double maxwellSeconds = computeMaxwellRelaxationSeconds(meanCrustTemperature);
        const double relaxationDecay = std::exp(-durationSeconds / std::max(maxwellSeconds, 1.0));
        columns.edgeElasticStrain[edgeIndex] = columns.edgeElasticStrain[edgeIndex] * relaxationDecay +
                                               linearThermalExpansionPerKelvin * meanCoolingKelvin;

        const double healingSeconds = computeDamageHealingTimescaleSeconds(meanCrustTemperature);
        const double healingDecay = std::exp(-durationSeconds / std::max(healingSeconds, 1.0));
        columns.edgeDamage[edgeIndex] = std::clamp(columns.edgeDamage[edgeIndex] * healingDecay, 0.0, 1.0);
        if (columns.edgeDamage[edgeIndex] < 1.0e-3) {
            columns.edgeDamage[edgeIndex] = 0.0;
            columns.edgeFractureTimeSeconds[edgeIndex] = -1.0;
        }

        const double baseByerleeStrength = computeByerleeNormalFaultStrengthPascals(
            thickness, planetColumns::referenceBasaltDensityKilogramsPerCubicMeter, gravity);
        edgeYieldStrengthPascals[edgeIndex] = baseByerleeStrength * columns.edgeStrengthFactor[edgeIndex];
    }

    // 3. Staggered elastic-brittle fracture cascade: solve matrix-free spherical membrane equilibrium, localize peak
    // overstress onto crack tips, relax fractured-edge pre-strain, and re-equilibrate to cast elastic stress shadows.
    MembraneSolverWorkspace workspace{};
    workspace.initializeGeometry(grid);
    std::vector<double> edgeSpringStiffness(edgeCount, 0.0);
    std::vector<double> edgeNormalStressPascals(edgeCount, 0.0);
    std::vector<std::pair<double, std::size_t>> failingEdges;
    failingEdges.reserve(edgeCount / 8U);

    ColumnFractureStepSummary summary{};
    const bool symmetricControl = (columns.parameters.seed == 0U);
    const std::size_t maximumEdgesPerPass = std::max<std::size_t>(
        1U, static_cast<std::size_t>(std::ceil(static_cast<double>(edgeCount) * maximumFracturedEdgeFractionPerPass)));

    for (std::uint32_t cascadePass = 0U; cascadePass < maximumFractureCascadePasses; ++cascadePass) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column fracture evolution cancelled");
        }
        summary.cascadePassesExecuted = cascadePass + 1U;

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double stiffnessFactor = computeDegradedStiffnessFactor(columns.edgeDamage[edgeIndex]);
            edgeSpringStiffness[edgeIndex] = biaxialMembraneFactor * stiffnessFactor * lithosphereYoungModulusPascals *
                                             edgeBrittleThickness[edgeIndex] *
                                             (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0));
        }

        // Assemble exact variational driving forces: thermoelastic pre-strain + GPE/ridge-push gradients.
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
                            0.5 * (columnGpePotential[neighborIndex] - potentialSelf) * edge.edgeLengthMeters;
                        force =
                            core::addVectors(force, core::scaleVector(tangent, thermalPullNewtons + gpePushNewtons));
                    }
                    const auto& normal = grid.cellDirections[cellIndex];
                    const double normalProjection = core::computeDotProduct(force, normal);
                    workspace.rightHandSideNewtons[cellIndex] =
                        core::subtractVectors(force, core::scaleVector(normal, normalProjection));
                }
            });

        const std::uint32_t passIterations =
            (cascadePass == 0U) ? initialPassMembraneSolverIterations : warmStartCascadeSolverIterations;
        const double solveTolerance = (cascadePass + 1U == maximumFractureCascadePasses)
                                          ? membraneSolverFinalTolerance
                                          : membraneSolverCascadeTolerance;
        const auto solveReport = solveMatrixFreeMembraneEquilibrium(
            grid, cellBasalStiffness, edgeSpringStiffness, workspace, passIterations, solveTolerance, workQueue);
        summary.totalLinearSolverIterations += solveReport.iterations;

        // Evaluate exact post-equilibrium tensile stresses and identify overstressed intact/partial edges.
        failingEdges.clear();
        double maximumOverstressRatio = 0.0;
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double openingMeters =
                computeEdgeNormalOpeningMeters(edge, workspace.displacementMeters[edge.firstCellIndex],
                                               workspace.displacementMeters[edge.secondCellIndex]);
            const double totalStrain =
                (openingMeters / std::max(edge.centerDistanceMeters, 1.0)) + columns.edgeElasticStrain[edgeIndex];
            const double stiffnessFactor = computeDegradedStiffnessFactor(columns.edgeDamage[edgeIndex]);
            const double normalStressPascals =
                biaxialMembraneFactor * stiffnessFactor * lithosphereYoungModulusPascals * totalStrain;
            edgeNormalStressPascals[edgeIndex] = normalStressPascals;

            const double yieldStrength = edgeYieldStrengthPascals[edgeIndex];
            if (columns.edgeDamage[edgeIndex] < damageFullFailureThreshold && yieldStrength > 1.0 &&
                normalStressPascals > yieldStrength) {
                const double overstressRatio = normalStressPascals / yieldStrength;
                maximumOverstressRatio = std::max(maximumOverstressRatio, overstressRatio);
                failingEdges.emplace_back(overstressRatio, edgeIndex);
            }
        }

        if (failingEdges.empty()) {
            break;
        }

        // On seeded runs, localize failure to the highest-overstress crack-tip band so elastic stress shadows protect
        // parallel flanks; on Seed 0 uniform spherical control, allow exact simultaneous symmetric yield.
        const double thresholdRatio =
            symmetricControl ? 1.0 : std::max(1.0, fractureLocalizationBandFraction * maximumOverstressRatio);
        if (!symmetricControl) {
            std::ranges::sort(failingEdges, [](const auto& left, const auto& right) noexcept {
                if (left.first != right.first) {
                    return left.first > right.first;
                }
                return left.second < right.second;
            });
        }

        std::size_t appliedFailures = 0U;
        for (const auto& [overstressRatio, edgeIndex] : failingEdges) {
            if (!symmetricControl && (overstressRatio < thresholdRatio || appliedFailures >= maximumEdgesPerPass)) {
                break;
            }
            const double previousDamage = columns.edgeDamage[edgeIndex];
            const double excessFraction = std::clamp(overstressRatio - 1.0, 0.05, 1.0);
            const double targetDamage = std::clamp(previousDamage + std::max(0.35, 1.25 * excessFraction), 0.0, 1.0);
            const double damageIncrement = targetDamage - previousDamage;
            if (damageIncrement > 0.0) {
                columns.edgeDamage[edgeIndex] = targetDamage;
                if (columns.edgeFractureTimeSeconds[edgeIndex] < 0.0 && targetDamage >= 0.35) {
                    columns.edgeFractureTimeSeconds[edgeIndex] = endSeconds;
                    ++summary.newlyFracturedEdgeCount;
                }
                const double releasedStrain = columns.edgeElasticStrain[edgeIndex] * (0.55 * damageIncrement);
                columns.edgeElasticStrain[edgeIndex] =
                    std::max(0.0, columns.edgeElasticStrain[edgeIndex] - releasedStrain);
                edgeInelasticStrainIncrement[edgeIndex] += std::abs(releasedStrain);
                ++appliedFailures;
            }
        }
        if (appliedFailures == 0U) {
            break;
        }
    }

    // 4. Project crisp edge-level fracture state onto column fields for visualization, inspection, and Slice 3
    // coupling.
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        if (columns.edgeDamage[edgeIndex] >= 0.05) {
            ++summary.activeDamagedEdgeCount;
        }
        summary.maximumEdgeDamage = std::max(summary.maximumEdgeDamage, columns.edgeDamage[edgeIndex]);
        summary.maximumTensileStressPascals =
            std::max(summary.maximumTensileStressPascals, edgeNormalStressPascals[edgeIndex]);
    }

    detail::dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            double peakStress = 0.0;
            double peakDamage = 0.0;
            double peakStrainIncrement = 0.0;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                peakStress = std::max(peakStress, std::abs(edgeNormalStressPascals[edgeIndex]));
                peakDamage = std::max(peakDamage, columns.edgeDamage[edgeIndex]);
                peakStrainIncrement = std::max(peakStrainIncrement, edgeInelasticStrainIncrement[edgeIndex]);
            }
            columns.tectonicStressPascals[cellIndex] = peakStress;
            columns.brittleDamage[cellIndex] = peakDamage;
            columns.strainRatePerSecond[cellIndex] = peakStrainIncrement / durationSeconds;
        }
    });
    for (const double strainRate : columns.strainRatePerSecond) {
        summary.maximumStrainRatePerSecond = std::max(summary.maximumStrainRatePerSecond, strainRate);
    }
    return summary;
}

} // namespace derivean::simulation::columnFracture
