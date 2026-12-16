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

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());

    const auto candidateCells = collectExpandedVoronoiNeighborhood(*surfaceGrid, touchedVoronoiCells);
    std::vector<std::pair<std::uint32_t, double>> excessFluidCells;
    excessFluidCells.reserve(candidateCells.size());
    for (const std::uint32_t candidateIndex : candidateCells) {
        const double excessThicknessMeters = computeLocalizedExcessFluidThicknessMeters(
            *surfaceGrid, crustalSurface, ownedSpeciesLookup, candidateIndex);
        if (excessThicknessMeters > 1.0e-4) {
            excessFluidCells.emplace_back(candidateIndex, excessThicknessMeters);
        }
    }
    if (excessFluidCells.empty()) {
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

    runFluidRowBands(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const core::Vector3Double pointDirection = cellUnitDirections[cellIndex];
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
                    evaluateSmoothVoronoiBrittleFields(sampleBuild.samples, pointDirection, localEast, localNorth,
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
                double lastViscosity = 100.0;
                std::uint32_t contributorCount = 0U;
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
                    const double baselineThickness =
                        record.localizedVolumeCubicMeters * (partitionWeight / record.partitionIntegralSquareMeters);
                    double focusedThickness = baselineThickness;
                    if (record.hasSpatialContrast) {
                        const double permeabilityWeight = evaluateFluidPermeabilityWeight(
                            geologyAffinity, evaluation.plasticDamage, record.baselineFloor, record.focusExponent);
                        focusedThickness = record.localizedVolumeCubicMeters * ((partitionWeight * permeabilityWeight) /
                                                                                record.weightedIntegralSquareMeters);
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
