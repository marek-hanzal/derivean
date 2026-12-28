#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"

#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "mesoscale-incision/fn/BuildPorousPermeabilityField.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceFluidHelpers.hpp"
#include "mesoscale-incision/fn/MesoscaleDrainageRouting.hpp"
#include "mesoscale-incision/fn/MesoscaleStratifiedEvolutionStep.hpp"
#include "mesoscale-incision/fn/SolveSubsurfaceFluidTable.hpp"
#include "mesoscale-incision/schema/MesoscaleRoutingGraph.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::mesoscaleIncision {

namespace {

void evaluateStructuralFieldRow(std::uint32_t rowIndex, DifferentialIncisionTile& tile,
                                const MesoscaleIncisionParameters& parameters) noexcept {
    const std::uint32_t gridSide = tile.gridSide;
    const std::uint32_t rowBaseIndex = rowIndex * gridSide;
    const bool hasPerNodeRegimeInputs = tile.nodeRegimeInputs.size() == static_cast<std::size_t>(gridSide) * gridSide;
    for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
        const std::uint32_t nodeIndex = rowBaseIndex + columnIndex;
        brittleDiscontinuity::TectonicStrainRegimeInput queryInput =
            hasPerNodeRegimeInputs ? tile.nodeRegimeInputs[nodeIndex] : tile.baseRegimeInput;
        if (!hasPerNodeRegimeInputs) {
            queryInput.crustMaterialOriginDirection =
                computeTileNodeOriginDirection(tile, rowIndex, columnIndex, parameters.planetRadiusMeters);
            queryInput.referenceDatumElevationMeters = tile.referenceDatumElevationMeters;
        }
        queryInput.elevationMeters = tile.surfaceElevationMeters[nodeIndex];
        queryInput.planetRadiusMeters = parameters.planetRadiusMeters;
        queryInput.worldSeed = parameters.worldSeed;

        if (!parameters.explicitDiscontinuityPlanes.empty()) {
            tile.structuralEvaluations[nodeIndex] = brittleDiscontinuity::evaluateBrittleDiscontinuityFieldWithPlanes(
                queryInput, parameters.explicitDiscontinuityPlanes);
        } else if (parameters.enableShellLatticeDiscontinuities) {
            tile.structuralEvaluations[nodeIndex] = brittleDiscontinuity::evaluateBrittleDiscontinuityField(queryInput);
        } else {
            tile.structuralEvaluations[nodeIndex] =
                brittleDiscontinuity::evaluateBrittleDiscontinuityFieldWithPlanes(queryInput, {});
        }
    }
}

[[nodiscard]] double computeTotalTileSolidVolumeCubicMeters(const DifferentialIncisionTile& tile) noexcept {
    const double cellAreaSquareMeters = tile.nodeSpacingMeters * tile.nodeSpacingMeters;
    return detail::computeCompensatedExactSum(tile.surfaceElevationMeters) * cellAreaSquareMeters;
}

} // namespace

DifferentialIncisionTile createDifferentialIncisionTile(const MesoscaleIncisionParameters& parameters,
                                                        const glm::dvec3& centerOriginDirection,
                                                        const glm::dvec3& preferredEastDirection,
                                                        double referenceDatumElevationMeters) {
    const std::uint32_t gridSide = parameters.coreSideCells + 2U * parameters.apronCells;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);

    glm::dvec3 eastUnit{};
    glm::dvec3 northUnit{};
    glm::dvec3 radialUpUnit{};
    brittleDiscontinuity::buildRightHandedTangentBasis(centerOriginDirection, preferredEastDirection, eastUnit,
                                                       northUnit, radialUpUnit);

    DifferentialIncisionTile tile{};
    tile.gridSide = gridSide;
    tile.coreSideCells = parameters.coreSideCells;
    tile.apronCells = parameters.apronCells;
    tile.nodeSpacingMeters = parameters.nodeSpacingMeters;
    tile.centerOriginDirection = radialUpUnit;
    tile.eastUnitDirection = eastUnit;
    tile.northUnitDirection = northUnit;
    tile.radialUpUnitDirection = radialUpUnit;
    tile.referenceDatumElevationMeters = referenceDatumElevationMeters;
    tile.baseRegimeInput.planetRadiusMeters = parameters.planetRadiusMeters;
    tile.baseRegimeInput.worldSeed = parameters.worldSeed;
    // Preserve un-projected planet-global strike direction so adjacent tiles project identically onto each shell site.
    tile.baseRegimeInput.principalStrikeUnitDirection =
        brittleDiscontinuity::normalizeDirectionOrFallback(preferredEastDirection, eastUnit);

    tile.surfaceElevationMeters.assign(nodeCount, referenceDatumElevationMeters);
    tile.initialElevationMeters.assign(nodeCount, referenceDatumElevationMeters);
    tile.tectonicUpliftRateMetersPerYear.assign(nodeCount, 0.0);
    tile.baseLevelElevationMeters.assign(nodeCount, referenceDatumElevationMeters - 1'000.0);
    tile.precipitationRateMetersPerSecond.assign(nodeCount, referenceRunoffDischargeRateMetersPerSecond);
    tile.boundaryInflowDischargeCubicMetersPerSecond.assign(nodeCount, 0.0);
    tile.glacierPresenceFraction.assign(nodeCount, 0.0);
    tile.vegetationCoverFraction.assign(nodeCount, 0.0);
    tile.submergedMask.assign(nodeCount, 0U);
    tile.boundaryOutletMask.assign(nodeCount, 0U);

    tile.alluviumDepthMeters.assign(nodeCount, 0.0);
    tile.talusDepthMeters.assign(nodeCount, 0.0);
    tile.accumulatedDischargeCubicMetersPerSecond.assign(nodeCount, 0.0);
    tile.exposedHorizonIndices.assign(nodeCount, 0U);
    tile.evaluatedErodibilityPerYear.assign(nodeCount, referenceStreamPowerErodibilityPerYear);
    tile.evaluatedCriticalSlopeGradient.assign(nodeCount, 1.0);
    tile.structuralEvaluations.resize(nodeCount);
    return tile;
}

glm::dvec3 computeTileNodeOriginDirection(const DifferentialIncisionTile& tile, std::uint32_t rowIndex,
                                          std::uint32_t columnIndex, double planetRadiusMeters) noexcept {
    const double safeRadiusMeters = std::max(planetRadiusMeters, brittleDiscontinuity::minimumPlanetRadiusMeters);
    const double halfSpanMeters = 0.5 * static_cast<double>(tile.gridSide - 1U) * tile.nodeSpacingMeters;
    const double eastMeters = static_cast<double>(columnIndex) * tile.nodeSpacingMeters - halfSpanMeters;
    const double northMeters = static_cast<double>(rowIndex) * tile.nodeSpacingMeters - halfSpanMeters;
    const glm::dvec3 tangentWorldMeters = tile.centerOriginDirection * safeRadiusMeters +
                                          tile.eastUnitDirection * eastMeters + tile.northUnitDirection * northMeters;
    return brittleDiscontinuity::normalizeDirectionOrFallback(tangentWorldMeters, tile.centerOriginDirection);
}

void solveMesoscaleIncisionTile(DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    if (gridSide == 0U || tile.surfaceElevationMeters.size() != nodeCount) {
        return;
    }

    tile.initialElevationMeters = tile.surfaceElevationMeters;
    tile.structuralEvaluations.resize(nodeCount);
    tile.alluviumDepthMeters.resize(nodeCount, 0.0);
    tile.talusDepthMeters.resize(nodeCount, 0.0);
    tile.accumulatedDischargeCubicMetersPerSecond.resize(nodeCount, 0.0);
    tile.exposedHorizonIndices.resize(nodeCount, 0U);
    tile.evaluatedErodibilityPerYear.resize(nodeCount, referenceStreamPowerErodibilityPerYear);
    tile.evaluatedCriticalSlopeGradient.resize(nodeCount, 1.0);

    tile.initialSolidVolumeCubicMeters = computeTotalTileSolidVolumeCubicMeters(tile);
    tile.cumulativeUpliftVolumeCubicMeters = 0.0;
    tile.cumulativeBoundarySedimentExportCubicMeters = 0.0;
    tile.cumulativeBoundaryHillslopeExportCubicMeters = 0.0;
    if (!parameters.enableSeepageSappingCoupling) {
        tile.subsurfaceFluidTable = SubsurfaceFluidTable{};
    }

    const auto evaluateStructuralGrid = [&]() {
        if (parameters.workQueue != nullptr && parameters.workQueue->threadCount() > 1U) {
            parameters.workQueue->runBatch(gridSide, [&](std::size_t rowIndex) {
                evaluateStructuralFieldRow(static_cast<std::uint32_t>(rowIndex), tile, parameters);
            });
        } else {
            for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
                evaluateStructuralFieldRow(rowIndex, tile, parameters);
            }
        }
    };

    evaluateStructuralGrid();

    MesoscaleRoutingGraph routingGraph{};
    for (std::uint32_t stepIndex = 0U; stepIndex < parameters.evolutionStepCount; ++stepIndex) {
        if (parameters.enableSeepageSappingCoupling) {
            buildPorousPermeabilityField(tile, parameters);
            solveSubsurfaceFluidTable(tile, parameters);
        }
        buildMesoscaleDrainageAndDischarge(tile, routingGraph);
        executeMesoscaleStratifiedEvolutionStep(tile, parameters, routingGraph);
        evaluateStructuralGrid();
    }

    buildPorousPermeabilityField(tile, parameters);
    solveSubsurfaceFluidTable(tile, parameters);
    buildMesoscaleDrainageAndDischarge(tile, routingGraph);
    tile.accumulatedDischargeCubicMetersPerSecond = routingGraph.accumulatedDischargeCubicMetersPerSecond;

    tile.finalSolidVolumeCubicMeters = computeTotalTileSolidVolumeCubicMeters(tile);
    const double expectedFinalVolumeCubicMeters =
        tile.initialSolidVolumeCubicMeters + tile.cumulativeUpliftVolumeCubicMeters -
        tile.cumulativeBoundarySedimentExportCubicMeters - tile.cumulativeBoundaryHillslopeExportCubicMeters;
    const double volumeReferenceScale =
        std::max({1.0, std::abs(tile.initialSolidVolumeCubicMeters), std::abs(tile.finalSolidVolumeCubicMeters),
                  tile.cumulativeUpliftVolumeCubicMeters + tile.cumulativeBoundarySedimentExportCubicMeters});
    tile.relativeSolidVolumeBalanceError =
        std::abs(tile.finalSolidVolumeCubicMeters - expectedFinalVolumeCubicMeters) / volumeReferenceScale;
}

} // namespace derivean::engine::mesoscaleIncision
