// Cohesive parallel viscoelastic elastoplastic spherical-shell lithospheric flexure evolution owner (376 lines):
// relaxes reference crustal load over Maxwell flexural timescale tau_flex(T_e), gates planetary hydrothermal elastic-
// core hydration on the deterministic solid-angle-weighted mean surface temperature, applies AT1 phase-field smoothing
// (l_0 = 90 km) to a transient flexural damage copy without blurring advected brittleDamage, delegates resolution-
// independent subduction trench shear and plastic-collapse-capped bending moments to TrenchFlexuralLoad.hpp, solves
// spherical SPD biharmonic flexure with the local shallow-shell (l >> 1) diagonal membrane approximation k_mem =
// E_eff * T_e / R^2 to Turcotte, Willemann, Haxby & Norberry (1981) Eq. 11 (<= 7% error for l >= 4, +33% at l = 2 for
// nu = 1/3, non-vanishing at l = 1; preserves variational SPD structure for spatially variable D(x), T_e(x)) plus
// Goetze-Evans / Burov-Diament yield-curvature softening, and idempotently updates zero-mean flexuralDeflectionMeters
// and elevationMeters with bitwise 1T == NT parity.
#include "column-flexure/fn/EvolveColumnFlexure.hpp"

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/SolveSphericalFlexure.hpp"
#include "column-flexure/fn/TrenchFlexuralLoad.hpp"
#include "column-mantle/fn/ScreenedHelmholtzSolver.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CompactTectonicsGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::columnFlexure {
namespace {

struct ColumnFlexureEvolutionWorkspace {
    SphericalFlexureWorkspace solverWorkspace;
    TrenchFlexuralLoadWorkspace trenchLoadWorkspace;
    std::vector<double> phaseFieldDamage;
    std::vector<double> elasticThicknessMeters;
    std::vector<double> baseFlexuralRigidityNewtonMeters;
    std::vector<double> flexuralRigidityNewtonMeters;
    std::vector<double> membraneStiffnessNewtonsPerCubicMeter;
    std::vector<double> unrelaxedLoadPascals;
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
            unrelaxedLoadPascals.resize(cellCount);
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

} // namespace

std::expected<ColumnFlexureStepSummary, std::string> evolveColumnFlexure(planetColumns::PlanetColumns& columns,
                                                                         const time::PhysicalInterval& interval,
                                                                         std::stop_token cancellation,
                                                                         core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column flexure evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || durationSeconds < 0.0) {
        return std::unexpected("Column flexure evolution requires a non-negative step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column flexure evolution cancelled");
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);

    thread_local ColumnFlexureEvolutionWorkspace threadLocalWorkspace{};
    ColumnFlexureEvolutionWorkspace& workspace = threadLocalWorkspace;
    workspace.resize(cellCount, chunkCount);
    const auto compactGeometry = columnTectonics::acquireCompactTectonicsGeometry(grid);

    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 1.0e-6);
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const double foundationStiffnessDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter * gravity;

    // Apply transient Bourdin-Francfort-Marigo AT1 phase-field smoothing (l_0 = 90 km) ONLY for flexural rigidity so
    // trenches and rift hinges transition smoothly across ~180 km without diffusing advected columns.brittleDamage.
    bool hasAnyBrittleDamage = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.brittleDamage[cellIndex] > 1.0e-6) {
            hasAnyBrittleDamage = true;
            break;
        }
    }
    if (hasAnyBrittleDamage) {
        std::copy(columns.brittleDamage.begin(), columns.brittleDamage.end(), workspace.phaseFieldDamage.begin());
        static_cast<void>(columnMantle::solveScreenedHelmholtzScalar(
            grid, columnTectonics::plateBoundaryPhaseFieldWidthMeters, columns.brittleDamage,
            workspace.phaseFieldDamage, true, workQueue));
    } else {
        std::fill(workspace.phaseFieldDamage.begin(), workspace.phaseFieldDamage.end(), 0.0);
    }

    // Compute deterministic solid-angle-weighted planetary mean surface temperature (1T == NT bitwise parity) to gate
    // planetary hydrothermal hydration globally without single-column 647 K -> 587 K T_e inversions on wet worlds.
    const double planetaryMeanSurfaceTemperatureKelvin =
        columns.parameters.enableAtmosphere
            ? planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians,
                                                           columns.surfaceTemperatureKelvin,
                                                           columns.surfaceTemperatureKelvin[0U], workQueue)
            : -1.0;

    // Pass 1 (Cells): Compute T_e, flexural rigidity D_i, damage-consistent local shallow-shell (l >> 1) diagonal
    // membrane restoring stiffness k_mem,i, integrate viscoelastic load relaxation over duration, and flag active
    // subduction trench cells.
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumElasticThickness = 0.0;
            std::uint8_t localHasTrenchLoad = 0U;

            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double elasticThickness =
                    computeEffectiveElasticThicknessMeters(columns, columnIndex, planetaryMeanSurfaceTemperatureKelvin);
                workspace.elasticThicknessMeters[columnIndex] = elasticThickness;
                localMaximumElasticThickness = std::max(localMaximumElasticThickness, elasticThickness);

                const double rawDamage = columns.brittleDamage[columnIndex];
                const double smoothedDamage = workspace.phaseFieldDamage[columnIndex];
                const double flexuralDamage =
                    hasAnyBrittleDamage
                        ? std::clamp(std::max(0.75 * rawDamage + 0.25 * smoothedDamage, 0.65 * smoothedDamage), 0.0,
                                     0.999)
                        : 0.0;
                const double baseRigidity =
                    computeEffectiveFlexuralRigidityNewtonMeters(elasticThickness, flexuralDamage);
                workspace.baseFlexuralRigidityNewtonMeters[columnIndex] = baseRigidity;
                workspace.flexuralRigidityNewtonMeters[columnIndex] = baseRigidity;
                workspace.membraneStiffnessNewtonsPerCubicMeter[columnIndex] =
                    computeSphericalMembraneStiffnessNewtonsPerCubicMeter(elasticThickness, flexuralDamage,
                                                                          planetRadiusMeters);

                const double currentCrustMassPerArea =
                    (columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex] +
                     columns.surfaceIronMassKilograms[columnIndex]) /
                    area;
                double relaxedMassPerArea = columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex];
                if (durationSeconds > 0.0) {
                    const double relaxationTimescale = computeFlexuralRelaxationTimescaleSeconds(
                        elasticThickness, columns.surfaceLiquidFraction[columnIndex]);
                    if (relaxationTimescale > 1.0) {
                        const double decayFactor = std::exp(-durationSeconds / relaxationTimescale);
                        relaxedMassPerArea =
                            currentCrustMassPerArea + (relaxedMassPerArea - currentCrustMassPerArea) * decayFactor;
                    } else {
                        relaxedMassPerArea = currentCrustMassPerArea;
                    }
                    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] = relaxedMassPerArea;
                }
                workspace.unrelaxedLoadPascals[columnIndex] = gravity * (currentCrustMassPerArea - relaxedMassPerArea);
                workspace.trenchDownwardForceNewtons[columnIndex] = 0.0;

                const std::uint8_t hasTrenchLoad = columns.slabPullForceNewtonsPerMeter[columnIndex] > 1.0 ? 1U : 0U;
                workspace.cellHasTrenchLoad[columnIndex] = hasTrenchLoad;
                localHasTrenchLoad = static_cast<std::uint8_t>(localHasTrenchLoad | hasTrenchLoad);
            }

            workspace.chunkMaximumElasticThickness[chunkIndex] = localMaximumElasticThickness;
            workspace.chunkHasTrenchLoad[chunkIndex] = localHasTrenchLoad;
        });

    bool hasAnyTrenchLoad = false;
    double maximumElasticThickness = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        hasAnyTrenchLoad = hasAnyTrenchLoad || (workspace.chunkHasTrenchLoad[chunkIndex] != 0U);
        maximumElasticThickness = std::max(maximumElasticThickness, workspace.chunkMaximumElasticThickness[chunkIndex]);
    }

    // Pass 1b (Active trench columns in canonical ascending cell order): Distribute trench shear forces and
    // plastic-collapse-capped bending moments deterministically so 1T == NT accumulation is bitwise identical.
    if (hasAnyTrenchLoad) {
        workspace.activeTrenchCells.clear();
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            if (workspace.chunkHasTrenchLoad[chunkIndex] == 0U) {
                continue;
            }
            const std::size_t beginIndex = chunkIndex * chunkSize;
            const std::size_t endIndex = std::min(beginIndex + chunkSize, static_cast<std::size_t>(cellCount));
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                if (workspace.cellHasTrenchLoad[cellIndex] != 0U) {
                    workspace.activeTrenchCells.push_back(static_cast<std::uint32_t>(cellIndex));
                }
            }
        }
        for (const std::uint32_t trenchCell : workspace.activeTrenchCells) {
            accumulateResolutionIndependentTrenchLoad(
                columns, grid, *compactGeometry, trenchCell, workspace.elasticThicknessMeters[trenchCell], gravity,
                planetRadiusMeters, workspace.trenchLoadWorkspace, workspace.trenchDownwardForceNewtons);
        }
    }

    // Pass 2 (Cells): Assemble total vertical downward force right-hand side.
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                workspace.rightHandSideNewtons[cellIndex] =
                    area * workspace.unrelaxedLoadPascals[cellIndex] + workspace.trenchDownwardForceNewtons[cellIndex];
            }
        });

    if (cancellation.stop_requested()) {
        return std::unexpected("Column flexure evolution cancelled");
    }

    // Pass 3: Solve variational SPD spherical biharmonic flexure with the local shallow-shell (l >> 1) diagonal
    // membrane restoring approximation (k_mem = E_eff * T_e / R^2 to Turcotte et al. 1981 Eq. 11), followed by up to
    // two elastoplastic yield-curvature Picard passes (Goetze & Evans 1979; McNutt 1984; Burov & Diament 1995) when
    // fiber bending stress 0.5 * E * T_e * |nabla^2 w| exceeds lithospheric flexural yield strength.
    const std::uint32_t effectiveMaximumIterations =
        std::max(maximumFlexureSolverIterations,
                 static_cast<std::uint32_t>(std::ceil(1.25 * std::sqrt(static_cast<double>(cellCount)))));
    FlexureSolveReport report = solveSphericalElasticFlexure(
        grid, workspace.flexuralRigidityNewtonMeters, foundationStiffnessDensity, workspace.rightHandSideNewtons,
        workspace.downwardDeflectionMeters, workspace.solverWorkspace, effectiveMaximumIterations,
        flexureSolverRelativeTolerance, workQueue, false, workspace.membraneStiffnessNewtonsPerCubicMeter);

    if (maximumElasticThickness > 1.0) {
        const auto laplacianGeometry = columnMantle::acquireCompactScalarLaplacianGeometry(grid);
        const auto* laplacianCells = laplacianGeometry->cells.data();
        constexpr std::uint32_t maximumElastoplasticPicardPasses = 2U;
        for (std::uint32_t yieldPass = 0U; yieldPass < maximumElastoplasticPicardPasses; ++yieldPass) {
            const double* deflectionPointer = workspace.downwardDeflectionMeters.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    std::uint8_t localYielding = 0U;
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const double elasticThickness = workspace.elasticThicknessMeters[cellIndex];
                        const double baseRigidity = workspace.baseFlexuralRigidityNewtonMeters[cellIndex];
                        if (!(elasticThickness > 1.0) || !(baseRigidity > 0.0)) {
                            continue;
                        }
                        const auto& cell = laplacianCells[cellIndex];
                        const double selfDeflection = deflectionPointer[cellIndex];
                        double discreteLaplacian = cell.geometricDiagonalSum * selfDeflection;
                        for (std::uint8_t slot = 0U; slot < cell.neighborCount; ++slot) {
                            discreteLaplacian -=
                                cell.geometricEdgeFactors[slot] * deflectionPointer[cell.neighborCellIndices[slot]];
                        }
                        const double curvaturePerMeter =
                            std::abs(discreteLaplacian) / std::max(cell.cellAreaSquareMeters, 1.0);
                        const double fiberBendingStressPascals =
                            0.5 * flexureYoungModulusPascals * elasticThickness * curvaturePerMeter;
                        if (fiberBendingStressPascals > lithosphericFlexuralYieldStressPascals) {
                            const double yieldSofteningFactor =
                                std::max(minimumFlexuralDamageRigidityFactor,
                                         lithosphericFlexuralYieldStressPascals / fiberBendingStressPascals);
                            workspace.flexuralRigidityNewtonMeters[cellIndex] = baseRigidity * yieldSofteningFactor;
                            localYielding = 1U;
                        } else {
                            workspace.flexuralRigidityNewtonMeters[cellIndex] = baseRigidity;
                        }
                    }
                    workspace.chunkHasYieldingFlexure[chunkIndex] = localYielding;
                });

            bool hasAnyYielding = false;
            for (const std::uint8_t flag : workspace.chunkHasYieldingFlexure) {
                if (flag != 0U) {
                    hasAnyYielding = true;
                    break;
                }
            }
            if (!hasAnyYielding) {
                break;
            }
            const FlexureSolveReport yieldedReport = solveSphericalElasticFlexure(
                grid, workspace.flexuralRigidityNewtonMeters, foundationStiffnessDensity,
                workspace.rightHandSideNewtons, workspace.downwardDeflectionMeters, workspace.solverWorkspace,
                effectiveMaximumIterations, flexureSolverRelativeTolerance, workQueue, true,
                workspace.membraneStiffnessNewtonsPerCubicMeter);
            report.iterations += yieldedReport.iterations;
            report.relativeResidual = yieldedReport.relativeResidual;
        }
    }

    // Pass 4 (Cells): Convert flexural deflection to exact zero-mean elevation departure and idempotently replace the
    // prior flexural departure on elevationMeters.
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWeightedOffset{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double rawOffset = (workspace.unrelaxedLoadPascals[cellIndex] / foundationStiffnessDensity) -
                                         workspace.downwardDeflectionMeters[cellIndex];
                workspace.rawFlexuralOffsetMeters[cellIndex] = rawOffset;
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localWeightedOffset, solidAngle * rawOffset);
                world::accumulate(localSolidAngle, solidAngle);
            }
            workspace.chunkWeightedOffsetSums[chunkIndex] = world::combined(localWeightedOffset);
            workspace.chunkSolidAngleSums[chunkIndex] = world::combined(localSolidAngle);
        });

    const double totalSolidAngle = planetColumns::sumDeterministicChunkTotals(workspace.chunkSolidAngleSums);
    const double meanFlexuralOffset =
        totalSolidAngle > 0.0
            ? (planetColumns::sumDeterministicChunkTotals(workspace.chunkWeightedOffsetSums) / totalSolidAngle)
            : 0.0;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMinimum = std::numeric_limits<double>::infinity();
            double localMaximum = -std::numeric_limits<double>::infinity();
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double zeroMeanOffset = workspace.rawFlexuralOffsetMeters[cellIndex] - meanFlexuralOffset;
                const double previousFlexuralDeflection = columns.flexuralDeflectionMeters[cellIndex];
                columns.flexuralDeflectionMeters[cellIndex] = zeroMeanOffset;
                columns.elevationMeters[cellIndex] += (zeroMeanOffset - previousFlexuralDeflection);
                localMinimum = std::min(localMinimum, zeroMeanOffset);
                localMaximum = std::max(localMaximum, zeroMeanOffset);
            }
            workspace.chunkMinimumDeflection[chunkIndex] = localMinimum;
            workspace.chunkMaximumDeflection[chunkIndex] = localMaximum;
        });

    ColumnFlexureStepSummary summary{};
    summary.solverIterations = report.iterations;
    summary.solverRelativeResidual = report.relativeResidual;
    summary.maximumEffectiveElasticThicknessMeters = maximumElasticThickness;
    summary.minimumFlexuralDeflectionMeters = std::numeric_limits<double>::infinity();
    summary.maximumFlexuralDeflectionMeters = -std::numeric_limits<double>::infinity();
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        summary.minimumFlexuralDeflectionMeters =
            std::min(summary.minimumFlexuralDeflectionMeters, workspace.chunkMinimumDeflection[chunkIndex]);
        summary.maximumFlexuralDeflectionMeters =
            std::max(summary.maximumFlexuralDeflectionMeters, workspace.chunkMaximumDeflection[chunkIndex]);
    }
    return summary;
}

} // namespace derivean::simulation::columnFlexure
