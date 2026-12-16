// Cohesive single-owner Stage A fluid redistribution pass (~298 lines): integrates local Voronoi permeability support
// and evaluates 50 km-wavelength smooth Shepard fluid focusing on a world-aligned coarse lattice (zero hot-planet
// stall).
#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ComputeVoronoiFluidQuadrature.hpp"
#include "regional-crust-cascade/fn/FilterLocalVoronoiSamples.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
#include "regional-crust-cascade/fn/RegionalVoronoiNeighborhoodHelpers.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/GeographicTangents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCellsConstant = regionalTileTotalSideCells;
constexpr std::size_t totalCellsConstant = regionalTileTotalCellCount;

struct FieldFluidRedistributionRecord {
    core::Vector3Double cellDirection{1.0, 0.0, 0.0};
    double localizedVolumeCubicMeters = 0.0;
    double partitionIntegralSquareMeters = 1.0;
    double weightedIntegralSquareMeters = 1.0;
    double focusExponent = 1.6;
    double baselineFloor = 0.08;
    double densityKilogramsPerCubicMeter = 2'950.0;
    double viscosityPascalSeconds = 100.0;
    double logViscosityPascalSeconds = 4.605170185988092;
    bool hasSpatialContrast = false;
};

struct CoarseFluidLatticeNode {
    float elevationDeltaMeters = 0.0f;
    float focusedFluidMeters = 0.0f;
    float densityKilogramsPerCubicMeter = 2'950.0f;
    float logViscosityPascalSeconds = 4.605170186f;
    bool touchedAnyRecord = false;
};

} // namespace

bool redistributeSurfaceFluidEdifices(const RegionalCrustSourceView& sourceView,
                                      std::span<const core::Vector3Double> cellUnitDirections,
                                      std::span<const std::uint32_t> touchedVoronoiCells,
                                      StageAKinematicFields& kinematicInOut, RegionalCrustTile& tileInOut,
                                      core::WorkQueue* workQueue) {
    const auto* surfaceGrid = sourceView.surfaceGrid;
    const auto* crustalSurface = sourceView.crustalSurface;
    if (surfaceGrid == nullptr || crustalSurface == nullptr || touchedVoronoiCells.empty() ||
        cellUnitDirections.size() != totalCellsConstant || tileInOut.elevationMeters.size() != totalCellsConstant ||
        tileInOut.emplacedFluidThicknessMeters.size() != totalCellsConstant ||
        crustalSurface->emplacedSurfaceFluidThicknessMeters.size() != surfaceGrid->totalCellCount) {
        return false;
    }

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());

    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const double radiusSquared = radiusMeters * radiusMeters;
    const double cellSpacingMeters =
        sourceView.characteristicCellSpacingMeters > 1'000.0
            ? sourceView.characteristicCellSpacingMeters
            : radiusMeters *
                  std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(std::max(surfaceGrid->totalCellCount, 1U)));
    const double blendRadiusMeters = 1.25 * cellSpacingMeters;
    const double inverseBlendRadiusSquared = 1.0 / (blendRadiusMeters * blendRadiusMeters);
    const double blendRatio = std::min(blendRadiusMeters / radiusMeters, 1.4);
    const double minimumDotProduct = 1.0 - 0.52 * blendRatio * blendRatio;
    const double conduitFeatureWidthMeters = std::clamp(0.06 * cellSpacingMeters, 2'600.0, 5'500.0);

    core::Vector3Double tileCenterDirection{};
    double tileBoundingChordMeters = 0.0;
    computeTileBoundingChord(cellUnitDirections, radiusMeters, tileCenterDirection, tileBoundingChordMeters);
    const double recordReachChordSquared =
        (tileBoundingChordMeters + 1.05 * blendRadiusMeters) * (tileBoundingChordMeters + 1.05 * blendRadiusMeters);

    const auto candidateCells = collectExpandedVoronoiNeighborhood(*surfaceGrid, touchedVoronoiCells);
    std::vector<std::pair<std::uint32_t, double>> excessFluidCells;
    excessFluidCells.reserve(candidateCells.size());
    for (const std::uint32_t candidateIndex : candidateCells) {
        const core::Vector3Double delta =
            core::subtractVectors(surfaceGrid->cellDirections[candidateIndex], tileCenterDirection);
        if (radiusSquared * core::computeDotProduct(delta, delta) > recordReachChordSquared) {
            continue;
        }
        const double excessThicknessMeters = computeLocalizedExcessFluidThicknessMeters(
            *surfaceGrid, crustalSurface, ownedSpeciesLookup, candidateIndex);
        if (excessThicknessMeters > 1.0e-4) {
            excessFluidCells.emplace_back(candidateIndex, excessThicknessMeters);
        }
    }
    if (excessFluidCells.empty()) {
        return false;
    }

    std::vector<std::uint32_t> excessIndices;
    excessIndices.reserve(excessFluidCells.size());
    for (const auto& [cellIndex, unused] : excessFluidCells) {
        excessIndices.push_back(cellIndex);
    }
    const auto fieldNeighborhood = collectExpandedVoronoiNeighborhood(*surfaceGrid, excessIndices);
    const auto sampleBuild = buildVoronoiBrittleFieldSamples(sourceView, ownedSpeciesLookup, fieldNeighborhood);
    if (sampleBuild.samples.empty()) {
        return false;
    }

    std::vector<FieldFluidRedistributionRecord> records;
    records.reserve(excessFluidCells.size());
    std::vector<VoronoiBrittleFieldSample> localSamplesScratch;
    for (const auto& [voronoiCell, excessThicknessMeters] : excessFluidCells) {
        const auto cellFields = readRegionalCrustSourceCell(sourceView, ownedSpeciesLookup, voronoiCell);
        const double cellAreaSquareMeters = radiusSquared * surfaceGrid->cellSolidAnglesSteradians[voronoiCell];
        const double viscosity = std::max(static_cast<double>(cellFields.surfaceFluidViscosityPascalSeconds), 1.0e-3);
        const double localizedVolumeCubicMeters =
            computeConstructibleLocalizedFluidVolumeCubicMeters(excessThicknessMeters, cellAreaSquareMeters, viscosity);
        if (!(localizedVolumeCubicMeters > 1.0)) {
            continue;
        }
        const double logViscosityFraction = std::clamp((std::log10(viscosity) - 2.0) / 4.0, 0.0, 1.0);
        const double focusExponent = 1.6 + 2.2 * logViscosityFraction;
        const double baselineFloor = 0.08 - 0.06 * logViscosityFraction;
        const core::Vector3Double cellDirection = surfaceGrid->cellDirections[voronoiCell];
        const auto quadrature = integrateVoronoiFluidPermeabilitySupport(
            cellDirection, sampleBuild.samples, radiusMeters, cellSpacingMeters, blendRadiusMeters,
            inverseBlendRadiusSquared, minimumDotProduct, conduitFeatureWidthMeters, baselineFloor, focusExponent,
            localSamplesScratch);
        if (!(quadrature.partitionIntegralSquareMeters > 1.0) || !(quadrature.weightedIntegralSquareMeters > 0.0)) {
            continue;
        }
        records.push_back(FieldFluidRedistributionRecord{
            .cellDirection = cellDirection,
            .localizedVolumeCubicMeters = localizedVolumeCubicMeters,
            .partitionIntegralSquareMeters = quadrature.partitionIntegralSquareMeters,
            .weightedIntegralSquareMeters = quadrature.weightedIntegralSquareMeters,
            .focusExponent = focusExponent,
            .baselineFloor = baselineFloor,
            .densityKilogramsPerCubicMeter =
                std::max(static_cast<double>(cellFields.surfaceFluidDensityKilogramsPerCubicMeter), 100.0),
            .viscosityPascalSeconds = viscosity,
            .logViscosityPascalSeconds = std::log(viscosity),
            .hasSpatialContrast = quadrature.hasSpatialContrast,
        });
    }
    if (records.empty()) {
        return false;
    }

    // Filter Shepard samples once to ONLY the ~12-22 cells within blendRadiusMeters of this tile, then evaluate on a
    // world-grid-aligned stride-4 (~1.0 km) lattice (resolves 2.6 km fissures cleanly with 0.000 m tile seams).
    std::vector<VoronoiBrittleFieldSample> tileLocalSamples;
    filterVoronoiBrittleSamplesByChord(sampleBuild.samples, tileCenterDirection, radiusMeters,
                                       tileBoundingChordMeters + 1.05 * blendRadiusMeters, tileLocalSamples);
    if (tileLocalSamples.empty()) {
        return false;
    }
    const auto latticeLayout = buildAlignedTileCoarseLatticeLayout(4U);
    const std::uint32_t latticeSide = static_cast<std::uint32_t>(latticeLayout.nodeIndices.size());
    std::vector<CoarseFluidLatticeNode> latticeNodes(static_cast<std::size_t>(latticeSide) * latticeSide);

    runRegionalTileRowBatches(
        latticeSide, workQueue, [&](std::uint32_t beginLatticeRow, std::uint32_t endLatticeRow) noexcept {
            for (std::uint32_t latticeRow = beginLatticeRow; latticeRow < endLatticeRow; ++latticeRow) {
                const std::uint32_t cellRow = latticeLayout.nodeIndices[latticeRow];
                const std::size_t cellRowOffset = static_cast<std::size_t>(cellRow) * sideCellsConstant;
                const std::size_t latticeRowOffset = static_cast<std::size_t>(latticeRow) * latticeSide;
                for (std::uint32_t latticeColumn = 0U; latticeColumn < latticeSide; ++latticeColumn) {
                    const std::uint32_t cellColumn = latticeLayout.nodeIndices[latticeColumn];
                    const core::Vector3Double pointDirection = cellUnitDirections[cellRowOffset + cellColumn];
                    bool touchesAnyRecord = false;
                    for (const auto& record : records) {
                        if (core::computeDotProduct(pointDirection, record.cellDirection) >= minimumDotProduct) {
                            touchesAnyRecord = true;
                            break;
                        }
                    }
                    if (!touchesAnyRecord) {
                        continue;
                    }
                    core::Vector3Double localEast{};
                    core::Vector3Double localNorth{};
                    core::computeGeographicEastNorthTangents(pointDirection, localEast, localNorth);
                    const auto evaluation =
                        evaluateSmoothVoronoiBrittleFields(tileLocalSamples, pointDirection, localEast, localNorth,
                                                           radiusMeters, inverseBlendRadiusSquared, minimumDotProduct);
                    if (!evaluation.valid || !(evaluation.totalPartitionWeight > 1.0e-12)) {
                        continue;
                    }
                    const double geologyAffinity = evaluateContinuousFieldConduitAffinity(
                        evaluation, cellSpacingMeters, radiusMeters, conduitFeatureWidthMeters);

                    double baselineFluidMeters = 0.0;
                    double focusedFluidMeters = 0.0;
                    double weightedDensitySum = 0.0;
                    double weightedLogViscositySum = 0.0;
                    for (const auto& record : records) {
                        if (core::computeDotProduct(pointDirection, record.cellDirection) < minimumDotProduct) {
                            continue;
                        }
                        const double rawBump = evaluateCompactPartitionBump(pointDirection, record.cellDirection,
                                                                            radiusMeters, inverseBlendRadiusSquared);
                        if (!(rawBump > 0.0)) {
                            continue;
                        }
                        const double partitionWeight = rawBump / evaluation.totalPartitionWeight;
                        const double baselineThickness = record.localizedVolumeCubicMeters *
                                                         (partitionWeight / record.partitionIntegralSquareMeters);
                        double focusedThickness = baselineThickness;
                        if (record.hasSpatialContrast) {
                            const double permeabilityWeight = evaluateFluidPermeabilityWeight(
                                geologyAffinity, evaluation.plasticDamage, record.baselineFloor, record.focusExponent);
                            focusedThickness =
                                record.localizedVolumeCubicMeters *
                                ((partitionWeight * permeabilityWeight) / record.weightedIntegralSquareMeters);
                        }
                        baselineFluidMeters += baselineThickness;
                        focusedFluidMeters += focusedThickness;
                        if (focusedThickness > 0.0) {
                            weightedDensitySum += focusedThickness * record.densityKilogramsPerCubicMeter;
                            weightedLogViscositySum += focusedThickness * record.logViscosityPascalSeconds;
                        }
                    }
                    auto& node = latticeNodes[latticeRowOffset + latticeColumn];
                    node.elevationDeltaMeters = static_cast<float>(focusedFluidMeters - baselineFluidMeters);
                    node.focusedFluidMeters = static_cast<float>(focusedFluidMeters);
                    node.touchedAnyRecord = true;
                    if (focusedFluidMeters > 1.0e-4) {
                        node.densityKilogramsPerCubicMeter =
                            static_cast<float>(weightedDensitySum / focusedFluidMeters);
                        node.logViscosityPascalSeconds =
                            static_cast<float>(weightedLogViscositySum / focusedFluidMeters);
                    }
                }
            }
        });

    const bool hasIntactLayer = tileInOut.intactElevationMeters.size() == totalCellsConstant;
    runRegionalTileRowBatches(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::uint32_t bracketY = latticeLayout.bracketIndex[row];
            const float fractionY = latticeLayout.bracketFraction[row];
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            const std::size_t latticeRow0 = static_cast<std::size_t>(bracketY) * latticeSide;
            const std::size_t latticeRow1 = static_cast<std::size_t>(bracketY + 1U) * latticeSide;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::uint32_t bracketX = latticeLayout.bracketIndex[column];
                const auto& node00 = latticeNodes[latticeRow0 + bracketX];
                const auto& node10 = latticeNodes[latticeRow0 + bracketX + 1U];
                const auto& node01 = latticeNodes[latticeRow1 + bracketX];
                const auto& node11 = latticeNodes[latticeRow1 + bracketX + 1U];
                if (!node00.touchedAnyRecord && !node10.touchedAnyRecord && !node01.touchedAnyRecord &&
                    !node11.touchedAnyRecord) {
                    continue;
                }
                const float fractionX = latticeLayout.bracketFraction[column];
                const float weight00 = (1.0f - fractionX) * (1.0f - fractionY);
                const float weight10 = fractionX * (1.0f - fractionY);
                const float weight01 = (1.0f - fractionX) * fractionY;
                const float weight11 = fractionX * fractionY;
                const std::size_t cellIndex = rowOffset + column;
                const float elevationDelta =
                    weight00 * node00.elevationDeltaMeters + weight10 * node10.elevationDeltaMeters +
                    weight01 * node01.elevationDeltaMeters + weight11 * node11.elevationDeltaMeters;
                const float focusedFluid =
                    std::max(0.0f, weight00 * node00.focusedFluidMeters + weight10 * node10.focusedFluidMeters +
                                       weight01 * node01.focusedFluidMeters + weight11 * node11.focusedFluidMeters);
                tileInOut.elevationMeters[cellIndex] += elevationDelta;
                tileInOut.emplacedFluidThicknessMeters[cellIndex] = focusedFluid;
                if (hasIntactLayer) {
                    tileInOut.intactElevationMeters[cellIndex] = tileInOut.elevationMeters[cellIndex] - focusedFluid;
                }
                if (focusedFluid > 1.0e-4f) {
                    const float density = weight00 * node00.densityKilogramsPerCubicMeter +
                                          weight10 * node10.densityKilogramsPerCubicMeter +
                                          weight01 * node01.densityKilogramsPerCubicMeter +
                                          weight11 * node11.densityKilogramsPerCubicMeter;
                    const float logViscosity =
                        weight00 * node00.logViscosityPascalSeconds + weight10 * node10.logViscosityPascalSeconds +
                        weight01 * node01.logViscosityPascalSeconds + weight11 * node11.logViscosityPascalSeconds;
                    kinematicInOut.fluidDensityKilogramsPerCubicMeter[cellIndex] = density;
                    kinematicInOut.fluidViscosityPascalSeconds[cellIndex] = std::exp(logViscosity);
                }
            }
        }
    });
    return true;
}

} // namespace derivean::engine::regionalCrustCascade
