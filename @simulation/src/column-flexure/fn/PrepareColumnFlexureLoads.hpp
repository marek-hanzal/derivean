#pragma once

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/TrenchFlexuralLoad.hpp"
#include "column-flexure/schema/ColumnFlexureEvolutionWorkspace.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFlexure::detail {

struct PreparedFlexureLoadSummary {
    double maximumElasticThicknessMeters = 0.0;
    bool hasCommittedFlexureWarmStart = false;
};

// Evaluates AT1 phase-field damage smoothing, T_e, rigidity D_i, shallow-shell membrane restoring stiffness,
// submarine restoring stiffness, Maxwell viscoelastic relaxation, deterministic trench load distribution, unified
// right-hand side force assembly, and optional committed-state warm-start seeding.
[[nodiscard]] inline PreparedFlexureLoadSummary prepareColumnFlexureLoadsAndWarmStart(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    double durationSeconds, double midpointElapsedSeconds, double planetaryMeanSurfaceTemperatureKelvin,
    double totalSpatialSurfaceWaterMassKilograms, double gravity, double planetRadiusMeters,
    double foundationStiffnessDensity, std::uint32_t cellCount, std::size_t chunkSize, std::size_t chunkCount,
    ColumnFlexureEvolutionWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;

    bool hasAnyBrittleDamage = false;
    bool hasCommittedFlexureWarmStart = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.brittleDamage[cellIndex] > 1.0e-6) {
            hasAnyBrittleDamage = true;
        }
        const double committedDeflection = columns.flexuralDeflectionMeters[cellIndex];
        if (std::isfinite(committedDeflection) && committedDeflection != 0.0) {
            hasCommittedFlexureWarmStart = true;
        }
        if (hasAnyBrittleDamage && hasCommittedFlexureWarmStart) {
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

                const double currentCrustMassPerArea =
                    planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(columns, columnIndex,
                                                                                                1.0 / area);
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
                workspace.nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] = relaxedMassPerArea;

                const double unrelaxedCrustAndCarbonateLoadPascals =
                    gravity * (currentCrustMassPerArea - relaxedMassPerArea);
                const double continentalIceMassKilograms =
                    columns.waterMassKilograms[columnIndex] > 0.0
                        ? 0.0
                        : std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]);
                const double continentalIceLoadPascals = gravity * (continentalIceMassKilograms / area);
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
                columns, grid, compactGeometry, trenchCell, workspace.elasticThicknessMeters[trenchCell], gravity,
                planetRadiusMeters, workspace.trenchLoadWorkspace, workspace.trenchDownwardForceNewtons);
        }
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                workspace.rightHandSideNewtons[cellIndex] =
                    area * workspace.submarineFoundationStiffnessNewtonsPerCubicMeter[cellIndex] *
                        workspace.airyDownwardDeflectionMeters[cellIndex] +
                    workspace.trenchDownwardForceNewtons[cellIndex];
                if (hasCommittedFlexureWarmStart) {
                    const double committedOffset = columns.flexuralDeflectionMeters[cellIndex];
                    workspace.downwardDeflectionMeters[cellIndex] =
                        std::isfinite(committedOffset)
                            ? (workspace.airyDownwardDeflectionMeters[cellIndex] - committedOffset)
                            : workspace.airyDownwardDeflectionMeters[cellIndex];
                }
            }
        });

    return PreparedFlexureLoadSummary{
        .maximumElasticThicknessMeters = maximumElasticThickness,
        .hasCommittedFlexureWarmStart = hasCommittedFlexureWarmStart,
    };
}

} // namespace derivean::simulation::columnFlexure::detail
