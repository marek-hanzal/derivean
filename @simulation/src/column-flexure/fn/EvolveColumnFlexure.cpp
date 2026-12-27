// Cohesive spherical thin-shell flexure orchestrator (293 lines): AT1 damage smoothing, submarine restoring stiffness
// (Watts 2001), crust + carbonate + continental ice + water + trench loading, elastoplastic PCG solve with strict
// convergence/finiteness rejection before state commit, and asthenospheric relaxation.
#include "column-flexure/fn/EvolveColumnFlexure.hpp"

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/ColumnFlexureStages.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/SolveSphericalFlexure.hpp"
#include "column-flexure/fn/TrenchFlexuralLoad.hpp"
#include "column-flexure/schema/ColumnFlexureEvolutionWorkspace.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>

namespace derivean::simulation::columnFlexure {

std::expected<ColumnFlexureStepSummary, std::string> evolveColumnFlexure(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue, std::span<const double> priorCommittedFlexuralDeflectionMeters,
    std::uint32_t maximumSolverIterationsOverride) {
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
    ColumnFlexureEvolutionWorkspace* const workspacePointer = &threadLocalWorkspace;
    ColumnFlexureEvolutionWorkspace& workspace = *workspacePointer;
    workspace.resize(cellCount, chunkCount);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);

    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 1.0e-6);
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const double foundationStiffnessDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter * gravity;

    const bool hasPriorCommittedFlexure =
        (priorCommittedFlexuralDeflectionMeters.size() == cellCount) && (durationSeconds > 0.0);
    const double quasiStaticFlexureHorizonSeconds =
        quasiStaticFlexuralPreservationRatio * asthenosphericFlexuralRelaxationTimescaleSeconds;
    const bool preserveQuasiStaticFlexure =
        hasPriorCommittedFlexure && (durationSeconds <= quasiStaticFlexureHorizonSeconds);

    // Compute deterministic solid-angle-weighted planetary mean surface temperature (1T == NT bitwise parity) to gate
    // planetary hydrothermal hydration globally without single-column 647 K -> 587 K T_e inversions on wet worlds.
    const double planetaryMeanSurfaceTemperatureKelvin =
        columns.parameters.enableAtmosphere
            ? planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians,
                                                           columns.surfaceTemperatureKelvin,
                                                           columns.surfaceTemperatureKelvin[0U], workQueue)
            : -1.0;
    const double totalSpatialSurfaceWaterMassKilograms =
        columns.parameters.enableAtmosphere ? columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns, workQueue)
                                            : 0.0;

    const double midpointElapsedSeconds = interval.beginSeconds.toDouble() + 0.5 * durationSeconds;
    if (preserveQuasiStaticFlexure) {
        // Sub-asthenospheric-relaxation interval (dt <= 1e-5 * tau_asthen ~ 18 days): integrate viscoelastic Maxwell
        // load relaxation over dt and preserve the committed zero-mean flexural deflection without biharmonic PCG
        // jitter or unphysical instantaneous flexural snapping (Cathles 1975; Watts 2001).
        return detail::evaluateQuasiStaticFlexuralRelaxationStep(
            columns, priorCommittedFlexuralDeflectionMeters, durationSeconds, midpointElapsedSeconds,
            planetaryMeanSurfaceTemperatureKelvin, totalSpatialSurfaceWaterMassKilograms, cellCount, chunkSize,
            chunkCount, workspace, workQueue);
    }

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
        static_cast<void>(sphericalMultigrid::solveScreenedHelmholtzScalar(
            grid, planetColumns::plateBoundaryPhaseFieldWidthMeters, columns.brittleDamage, workspace.phaseFieldDamage,
            true, workQueue));
    } else {
        std::fill(workspace.phaseFieldDamage.begin(), workspace.phaseFieldDamage.end(), 0.0);
    }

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
                const double elasticThickness = computeEffectiveElasticThicknessMeters(
                    columns, columnIndex, planetaryMeanSurfaceTemperatureKelvin, totalSpatialSurfaceWaterMassKilograms,
                    midpointElapsedSeconds);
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

                const double waterDepthMeters = std::max(0.0, columns.waterMassKilograms[columnIndex]) /
                                                (area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
                workspace.submarineFoundationStiffnessNewtonsPerCubicMeter[columnIndex] =
                    computeSubmarineFoundationStiffnessNewtonsPerCubicMeter(waterDepthMeters, gravity);

                const double carbonateRockMassKilograms =
                    std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) *
                    planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
                const double currentCrustMassPerArea =
                    (columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex] +
                     columns.surfaceIronMassKilograms[columnIndex] + carbonateRockMassKilograms) /
                    area;
                double relaxedMassPerArea = columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex];
                if (durationSeconds > 0.0) {
                    const double relaxationTimescale = computeFlexuralRelaxationTimescaleSeconds(
                        elasticThickness, columns.surfaceLiquidFraction[columnIndex]);
                    if (relaxationTimescale > 1.0) {
                        const double relaxationFraction = -std::expm1(-durationSeconds / relaxationTimescale);
                        relaxedMassPerArea += (currentCrustMassPerArea - relaxedMassPerArea) * relaxationFraction;
                    } else {
                        relaxedMassPerArea = currentCrustMassPerArea;
                    }
                }
                // Stage relaxed crustal mass in workspace and commit into columns ONLY after PCG convergence passes.
                workspace.nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] = relaxedMassPerArea;

                const double unrelaxedCrustAndCarbonateLoadPascals =
                    gravity * (currentCrustMassPerArea - relaxedMassPerArea);
                const double continentalIceMassKilograms =
                    columns.waterMassKilograms[columnIndex] > 0.0
                        ? 0.0
                        : std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]);
                const double continentalIceLoadPascals = gravity * (continentalIceMassKilograms / area);
                // Recover exact unflexed water depth (excluding flexural trench infill / forebulge displacement) so
                // submarine restoring stiffness (rho_m - rho_w) * g handles ocean-infill coupling without double-
                // counting water load over rigid plates while reducing identically to Airy in the T_e -> 0 limit.
                const double unflexedWaterDepthMeters =
                    waterDepthMeters > 0.0
                        ? std::max(0.0, waterDepthMeters + columns.flexuralDeflectionMeters[columnIndex])
                        : 0.0;
                const double waterLoadPascals =
                    planetColumns::referenceWaterDensityKilogramsPerCubicMeter * gravity * unflexedWaterDepthMeters;
                const double totalAiryLoadPascals =
                    unrelaxedCrustAndCarbonateLoadPascals + continentalIceLoadPascals + waterLoadPascals;
                workspace.unrelaxedLoadPascals[columnIndex] = totalAiryLoadPascals;
                workspace.airyDownwardDeflectionMeters[columnIndex] = totalAiryLoadPascals / foundationStiffnessDensity;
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

    // Pass 2 (Cells): Assemble total vertical downward force right-hand side using submarine restoring stiffness
    // k_sub,i = (rho_m - f_sub,i * rho_w) * g so submarine trenches, seamounts, continental ice sheets, carbonates,
    // and narrow ocean/lake water loads satisfy one unified thin-shell PDE reducing exactly to Airy as T_e -> 0.
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                workspace.rightHandSideNewtons[cellIndex] =
                    area * workspace.submarineFoundationStiffnessNewtonsPerCubicMeter[cellIndex] *
                        workspace.airyDownwardDeflectionMeters[cellIndex] +
                    workspace.trenchDownwardForceNewtons[cellIndex];
            }
        });

    if (cancellation.stop_requested()) {
        return std::unexpected("Column flexure evolution cancelled");
    }

    // Pass 3: Solve variational SPD spherical biharmonic flexure with submarine restoring stiffness and the local
    // shallow-shell (l >> 1) diagonal membrane restoring approximation (k_mem = E_eff * T_e / R^2 to Turcotte et al.
    // 1981 Eq. 11), followed by up to two elastoplastic yield-curvature Picard passes (Goetze & Evans 1979; McNutt
    // 1984; Burov & Diament 1995).
    const std::uint32_t defaultMaximumIterations =
        std::max(maximumFlexureSolverIterations,
                 static_cast<std::uint32_t>(std::ceil(1.25 * std::sqrt(static_cast<double>(cellCount)))));
    const std::uint32_t effectiveMaximumIterations =
        maximumSolverIterationsOverride > 0U ? maximumSolverIterationsOverride : defaultMaximumIterations;
    FlexureSolveReport report = solveSphericalElasticFlexure(
        grid, workspace.flexuralRigidityNewtonMeters, foundationStiffnessDensity, workspace.rightHandSideNewtons,
        workspace.downwardDeflectionMeters, workspace.solverWorkspace, effectiveMaximumIterations,
        flexureSolverRelativeTolerance, workQueue, false, workspace.membraneStiffnessNewtonsPerCubicMeter,
        workspace.submarineFoundationStiffnessNewtonsPerCubicMeter);

    if (report.converged && maximumElasticThickness > 1.0) {
        detail::applyElastoplasticFlexuralYielding(grid, cellCount, chunkSize, foundationStiffnessDensity,
                                                   effectiveMaximumIterations, workspace, report, workQueue);
    }

    // Reject cleanly without mutating columns if PCG failed to converge or produced any non-finite deflection.
    bool allDeflectionsFinite = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(workspace.downwardDeflectionMeters[cellIndex])) {
            allDeflectionsFinite = false;
            break;
        }
    }
    if (!report.converged || !std::isfinite(report.relativeResidual) || !allDeflectionsFinite) {
        return std::unexpected(std::format(
            "Column flexure PCG solver failed to converge (iterations={}, relativeResidual={:.3e}, tolerance={:.3e})",
            report.iterations, report.relativeResidual, flexureSolverRelativeTolerance));
    }

    if (durationSeconds > 0.0) {
        std::copy(workspace.nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter.begin(),
                  workspace.nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter.end(),
                  columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter.begin());
    }

    // Pass 4 (Cells): Convert flexural deflection to exact zero-mean elevation departure with asthenospheric viscous
    // relaxation over finite durationSeconds (identically equilibrium for dt == 0 or dt >= 1 Myr).
    const double asthenosphericRelaxationDecay =
        hasPriorCommittedFlexure ? std::exp(-durationSeconds / asthenosphericFlexuralRelaxationTimescaleSeconds) : 0.0;
    return detail::commitZeroMeanFlexuralDeflection(
        columns, cellCount, chunkSize, chunkCount, maximumElasticThickness, report, workspace, workQueue,
        priorCommittedFlexuralDeflectionMeters,
        asthenosphericRelaxationDecay > 1.0e-12 ? asthenosphericRelaxationDecay : 0.0);
}

} // namespace derivean::simulation::columnFlexure
