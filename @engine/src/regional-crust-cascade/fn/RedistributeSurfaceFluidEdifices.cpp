// Cohesive single-owner Stage A fluid edifice redistribution pass (~357 lines): filters Voronoi fluid records and
// Shepard samples to the tile bounding sphere, runs 16x16 world-fixed permeability quadrature, evaluates smooth brittle
// affinity on a world-grid-aligned stride-4 coarse lattice, and splats conserved fluid thickness onto the 304x304 tile.
#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ComputeVoronoiFluidQuadrature.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RegionalVoronoiNeighborhoodHelpers.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/GeographicTangents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCellsConstant = regionalTileTotalSideCells;
constexpr std::size_t totalCellsConstant = regionalTileTotalCellCount;
constexpr std::uint32_t coarseLatticeStride = 4U;
constexpr std::uint32_t coarseLatticeCount = (sideCellsConstant - 1U) / coarseLatticeStride + 2U;

struct FieldFluidRedistributionRecord {
    core::Vector3Double cellDirection{1.0, 0.0, 0.0};
    double volumeOverPartitionIntegral = 0.0;
    double volumeOverWeightedIntegral = 0.0;
    double focusExponent = 1.6;
    double baselineFloor = 0.08;
    double densityKilogramsPerCubicMeter = 2'950.0;
    double viscosityPascalSeconds = 100.0;
    double logViscosityPascalSeconds = 4.605170185988092;
    bool hasSpatialContrast = false;
};

struct CoarseFluidFieldNode {
    double geologyAffinity = 0.0;
    double plasticDamage = 0.0;
    double totalPartitionWeight = 0.0;
    bool valid = false;
};

// World-grid-aligned stride-4 indices {0, 4, 8, ..., 300, 303}: halo=24 and core=256 are multiples of 4 so adjacent
// tiles evaluate bit-for-bit identical lattice nodes across the full 20-cell active solver overlap (> 18 steps).
[[nodiscard]] constexpr std::array<std::uint32_t, coarseLatticeCount> buildAlignedFluidCoarseIndices() noexcept {
    std::array<std::uint32_t, coarseLatticeCount> indices{};
    for (std::uint32_t slot = 0U; slot + 1U < coarseLatticeCount; ++slot) {
        indices[slot] = slot * coarseLatticeStride;
    }
    indices[coarseLatticeCount - 1U] = sideCellsConstant - 1U;
    return indices;
}

template <typename Body> void runFluidRowBands(std::uint32_t rowCount, core::WorkQueue* workQueue, Body&& body) {
    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(rowCount) + rowsPerBatch - 1U) / rowsPerBatch;
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
            const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, rowCount);
            body(beginRow, endRow);
        });
    } else {
        body(0U, rowCount);
    }
}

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

    constexpr std::uint32_t centerCellAxis = sideCellsConstant / 2U;
    const core::Vector3Double tileCenterDirection =
        cellUnitDirections[static_cast<std::size_t>(centerCellAxis) * sideCellsConstant + centerCellAxis];
    const std::array<std::size_t, 4U> cornerIndices{
        0U,
        static_cast<std::size_t>(sideCellsConstant - 1U),
        static_cast<std::size_t>(sideCellsConstant - 1U) * sideCellsConstant,
        totalCellsConstant - 1U,
    };
    double maximumCornerChordSquared = 0.0;
    for (const std::size_t cornerIndex : cornerIndices) {
        const core::Vector3Double cornerChord = core::scaleVector(
            core::subtractVectors(cellUnitDirections[cornerIndex], tileCenterDirection), radiusMeters);
        maximumCornerChordSquared =
            std::max(maximumCornerChordSquared, core::computeDotProduct(cornerChord, cornerChord));
    }
    const double tileBoundingRadiusMeters = 1.02 * std::sqrt(maximumCornerChordSquared);
    const double tileSupportRadiusMeters = tileBoundingRadiusMeters + 1.05 * blendRadiusMeters;
    const double tileSupportRatio = std::min(tileSupportRadiusMeters / radiusMeters, 2.0);
    const double minimumTileSupportDotProduct = 1.0 - 0.5 * tileSupportRatio * tileSupportRatio;

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());

    const auto candidateCells = collectExpandedVoronoiNeighborhood(*surfaceGrid, touchedVoronoiCells);
    std::vector<std::pair<std::uint32_t, double>> excessFluidCells;
    excessFluidCells.reserve(candidateCells.size());
    for (const std::uint32_t candidateIndex : candidateCells) {
        if (core::computeDotProduct(surfaceGrid->cellDirections[candidateIndex], tileCenterDirection) <
            minimumTileSupportDotProduct) {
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

    std::vector<VoronoiBrittleFieldSample> tileSamples;
    tileSamples.reserve(sampleBuild.samples.size());
    for (const auto& sample : sampleBuild.samples) {
        if (core::computeDotProduct(sample.unitDirection, tileCenterDirection) >= minimumTileSupportDotProduct) {
            tileSamples.push_back(sample);
        }
    }
    if (tileSamples.empty()) {
        return false;
    }

    std::vector<FieldFluidRedistributionRecord> candidateRecords(excessFluidCells.size());
    std::vector<std::uint8_t> candidateValid(excessFluidCells.size(), 0U);
    const auto evaluateCandidateRecord = [&](std::size_t recordSlot) noexcept {
        const auto [voronoiCell, excessThicknessMeters] = excessFluidCells[recordSlot];
        const auto cellFields = readRegionalCrustSourceCell(sourceView, ownedSpeciesLookup, voronoiCell);
        const double cellAreaSquareMeters = radiusSquared * surfaceGrid->cellSolidAnglesSteradians[voronoiCell];
        const double viscosity = std::max(static_cast<double>(cellFields.surfaceFluidViscosityPascalSeconds), 1.0e-3);
        const double localizedVolumeCubicMeters =
            computeConstructibleLocalizedFluidVolumeCubicMeters(excessThicknessMeters, cellAreaSquareMeters, viscosity);
        if (!(localizedVolumeCubicMeters > 1.0)) {
            return;
        }
        const double logViscosityFraction = std::clamp((std::log10(viscosity) - 2.0) / 4.0, 0.0, 1.0);
        const double focusExponent = 1.6 + 2.2 * logViscosityFraction;
        const double baselineFloor = 0.08 - 0.06 * logViscosityFraction;
        const core::Vector3Double cellDirection = surfaceGrid->cellDirections[voronoiCell];
        std::vector<VoronoiBrittleFieldSample> localSamplesScratch;
        const auto quadrature = integrateVoronoiFluidPermeabilitySupport(
            cellDirection, sampleBuild.samples, radiusMeters, cellSpacingMeters, blendRadiusMeters,
            inverseBlendRadiusSquared, minimumDotProduct, conduitFeatureWidthMeters, baselineFloor, focusExponent,
            localSamplesScratch);
        if (!(quadrature.partitionIntegralSquareMeters > 1.0) || !(quadrature.weightedIntegralSquareMeters > 0.0)) {
            return;
        }
        candidateRecords[recordSlot] = FieldFluidRedistributionRecord{
            .cellDirection = cellDirection,
            .volumeOverPartitionIntegral = localizedVolumeCubicMeters / quadrature.partitionIntegralSquareMeters,
            .volumeOverWeightedIntegral = localizedVolumeCubicMeters / quadrature.weightedIntegralSquareMeters,
            .focusExponent = focusExponent,
            .baselineFloor = baselineFloor,
            .densityKilogramsPerCubicMeter =
                std::max(static_cast<double>(cellFields.surfaceFluidDensityKilogramsPerCubicMeter), 100.0),
            .viscosityPascalSeconds = viscosity,
            .logViscosityPascalSeconds = std::log(viscosity),
            .hasSpatialContrast = quadrature.hasSpatialContrast,
        };
        candidateValid[recordSlot] = 1U;
    };
    if (workQueue != nullptr && excessFluidCells.size() > 1U) {
        workQueue->runBatch(excessFluidCells.size(), evaluateCandidateRecord);
    } else {
        for (std::size_t recordSlot = 0U; recordSlot < excessFluidCells.size(); ++recordSlot) {
            evaluateCandidateRecord(recordSlot);
        }
    }

    std::vector<FieldFluidRedistributionRecord> tileRecords;
    tileRecords.reserve(excessFluidCells.size());
    for (std::size_t recordSlot = 0U; recordSlot < excessFluidCells.size(); ++recordSlot) {
        if (candidateValid[recordSlot] != 0U) {
            tileRecords.push_back(candidateRecords[recordSlot]);
        }
    }
    if (tileRecords.empty()) {
        return false;
    }

    constexpr auto coarseIndices = buildAlignedFluidCoarseIndices();
    std::vector<CoarseFluidFieldNode> coarseNodes(static_cast<std::size_t>(coarseLatticeCount) * coarseLatticeCount);
    runFluidRowBands(
        coarseLatticeCount, workQueue, [&](std::uint32_t beginLatticeRow, std::uint32_t endLatticeRow) noexcept {
            for (std::uint32_t latticeRow = beginLatticeRow; latticeRow < endLatticeRow; ++latticeRow) {
                const std::size_t tileRowOffset =
                    static_cast<std::size_t>(coarseIndices[latticeRow]) * sideCellsConstant;
                const std::size_t coarseRowOffset = static_cast<std::size_t>(latticeRow) * coarseLatticeCount;
                for (std::uint32_t latticeColumn = 0U; latticeColumn < coarseLatticeCount; ++latticeColumn) {
                    const core::Vector3Double pointDirection =
                        cellUnitDirections[tileRowOffset + coarseIndices[latticeColumn]];
                    core::Vector3Double localEast{};
                    core::Vector3Double localNorth{};
                    core::computeGeographicEastNorthTangents(pointDirection, localEast, localNorth);
                    const auto evaluation =
                        evaluateSmoothVoronoiBrittleFields(tileSamples, pointDirection, localEast, localNorth,
                                                           radiusMeters, inverseBlendRadiusSquared, minimumDotProduct);
                    if (evaluation.valid && evaluation.totalPartitionWeight > 1.0e-12) {
                        coarseNodes[coarseRowOffset + latticeColumn] = CoarseFluidFieldNode{
                            .geologyAffinity = evaluateContinuousFieldConduitAffinity(
                                evaluation, cellSpacingMeters, radiusMeters, conduitFeatureWidthMeters),
                            .plasticDamage = evaluation.plasticDamage,
                            .totalPartitionWeight = evaluation.totalPartitionWeight,
                            .valid = true,
                        };
                    }
                }
            }
        });

    std::array<std::uint32_t, sideCellsConstant> bracketIndex{};
    std::array<double, sideCellsConstant> bracketFraction{};
    std::uint32_t currentBracket = 0U;
    for (std::uint32_t index = 0U; index < sideCellsConstant; ++index) {
        while (currentBracket + 2U < coarseLatticeCount && index >= coarseIndices[currentBracket + 1U]) {
            ++currentBracket;
        }
        bracketIndex[index] = currentBracket;
        const double span = static_cast<double>(coarseIndices[currentBracket + 1U] - coarseIndices[currentBracket]);
        bracketFraction[index] =
            span > 0.0 ? std::clamp(static_cast<double>(index - coarseIndices[currentBracket]) / span, 0.0, 1.0) : 0.0;
    }

    runFluidRowBands(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            const std::size_t coarseRow0 = static_cast<std::size_t>(bracketIndex[row]) * coarseLatticeCount;
            const std::size_t coarseRow1 = coarseRow0 + coarseLatticeCount;
            const double weightRow1 = bracketFraction[row];
            const double weightRow0 = 1.0 - weightRow1;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::uint32_t columnBracket = bracketIndex[column];
                const auto& node00 = coarseNodes[coarseRow0 + columnBracket];
                const auto& node10 = coarseNodes[coarseRow0 + columnBracket + 1U];
                const auto& node01 = coarseNodes[coarseRow1 + columnBracket];
                const auto& node11 = coarseNodes[coarseRow1 + columnBracket + 1U];
                if (!(node00.valid && node10.valid && node01.valid && node11.valid)) {
                    continue;
                }
                const double weightColumn1 = bracketFraction[column];
                const double weightColumn0 = 1.0 - weightColumn1;
                const double weight00 = weightRow0 * weightColumn0;
                const double weight10 = weightRow0 * weightColumn1;
                const double weight01 = weightRow1 * weightColumn0;
                const double weight11 = weightRow1 * weightColumn1;
                const double totalPartitionWeight =
                    weight00 * node00.totalPartitionWeight + weight10 * node10.totalPartitionWeight +
                    weight01 * node01.totalPartitionWeight + weight11 * node11.totalPartitionWeight;
                if (!(totalPartitionWeight > 1.0e-12)) {
                    continue;
                }
                const double geologyAffinity = weight00 * node00.geologyAffinity + weight10 * node10.geologyAffinity +
                                               weight01 * node01.geologyAffinity + weight11 * node11.geologyAffinity;
                const double plasticDamage = weight00 * node00.plasticDamage + weight10 * node10.plasticDamage +
                                             weight01 * node01.plasticDamage + weight11 * node11.plasticDamage;

                const std::size_t cellIndex = rowOffset + column;
                const core::Vector3Double pointDirection = cellUnitDirections[cellIndex];
                const double inverseTotalPartitionWeight = 1.0 / totalPartitionWeight;
                double baselineFluidMeters = 0.0;
                double focusedFluidMeters = 0.0;
                double weightedDensitySum = 0.0;
                double weightedLogViscositySum = 0.0;
                double lastViscosity = 100.0;
                std::uint32_t contributorCount = 0U;
                for (const auto& record : tileRecords) {
                    if (core::computeDotProduct(pointDirection, record.cellDirection) < minimumDotProduct) {
                        continue;
                    }
                    const double rawBump = evaluateCompactPartitionBump(pointDirection, record.cellDirection,
                                                                        radiusMeters, inverseBlendRadiusSquared);
                    if (!(rawBump > 0.0)) {
                        continue;
                    }
                    const double partitionWeight = rawBump * inverseTotalPartitionWeight;
                    const double baselineThickness = partitionWeight * record.volumeOverPartitionIntegral;
                    double focusedThickness = baselineThickness;
                    if (record.hasSpatialContrast) {
                        const double permeabilityWeight = evaluateFluidPermeabilityWeight(
                            geologyAffinity, plasticDamage, record.baselineFloor, record.focusExponent);
                        focusedThickness = (partitionWeight * permeabilityWeight) * record.volumeOverWeightedIntegral;
                    }
                    baselineFluidMeters += baselineThickness;
                    focusedFluidMeters += focusedThickness;
                    if (focusedThickness > 0.0) {
                        weightedDensitySum += focusedThickness * record.densityKilogramsPerCubicMeter;
                        weightedLogViscositySum += focusedThickness * record.logViscosityPascalSeconds;
                        lastViscosity = record.viscosityPascalSeconds;
                        ++contributorCount;
                    }
                }
                if (contributorCount == 0U) {
                    continue;
                }

                tileInOut.elevationMeters[cellIndex] += static_cast<float>(focusedFluidMeters - baselineFluidMeters);
                tileInOut.emplacedFluidThicknessMeters[cellIndex] = static_cast<float>(focusedFluidMeters);
                if (focusedFluidMeters > 1.0e-4) {
                    kinematicInOut.fluidDensityKilogramsPerCubicMeter[cellIndex] =
                        static_cast<float>(weightedDensitySum / focusedFluidMeters);
                    kinematicInOut.fluidViscosityPascalSeconds[cellIndex] = static_cast<float>(
                        contributorCount == 1U ? lastViscosity
                                               : std::exp(weightedLogViscositySum / focusedFluidMeters));
                }
            }
        }
    });
    return true;
}

} // namespace derivean::engine::regionalCrustCascade
