#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateVoronoiCellStressFrame.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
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
constexpr double summitDepressionRadiusRatio = 0.24;
constexpr double summitDepressionDecayRate = 1.0 / (summitDepressionRadiusRatio * summitDepressionRadiusRatio);

struct LocalizedFluidEdificeRecord {
    core::Vector3Double conduitDirection{1.0, 0.0, 0.0};
    core::Vector3Double strikeUnit{0.0, 1.0, 0.0};
    core::Vector3Double normalUnit{0.0, 0.0, 1.0};
    double minimumDotProduct = 1.0;
    double inverseSemiAxisStrike = 1.0;
    double inverseSemiAxisNormal = 1.0;
    double peakHeightScaleMeters = 0.0;
    double summitCollapseFraction = 0.0;
    double densityKilogramsPerCubicMeter = 2'950.0;
    double viscosityPascalSeconds = 100.0;
    double logViscosityPascalSeconds = 4.605170185988092;
};

template <typename Body> void runEdificeRowBands(std::uint32_t rowCount, core::WorkQueue* workQueue, Body&& body) {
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

double evaluateCompactEdificeRadialKernel(double normalizedRadiusSquared, double summitCollapseFraction) noexcept {
    if (!(normalizedRadiusSquared < 1.0)) {
        return 0.0;
    }
    const double safeRadiusSquared = std::max(normalizedRadiusSquared, 0.0);
    const double envelope = 1.0 - safeRadiusSquared;
    const double domeProfile = envelope * envelope * envelope;
    const double clampedCollapse = std::clamp(summitCollapseFraction, 0.0, 0.45);
    const double collapseFactor = 1.0 - clampedCollapse * std::exp(-safeRadiusSquared * summitDepressionDecayRate);
    return domeProfile * collapseFactor;
}

double computeCompactEdificeDiskIntegral(double summitCollapseFraction) noexcept {
    constexpr double alpha = summitDepressionDecayRate;
    const double inverseAlpha = 1.0 / alpha;
    const double inverseAlphaSquared = inverseAlpha * inverseAlpha;
    const double inverseAlphaCubed = inverseAlphaSquared * inverseAlpha;
    const double inverseAlphaFourth = inverseAlphaCubed * inverseAlpha;
    const double collapseIntegral = inverseAlpha - 3.0 * inverseAlphaSquared + 6.0 * inverseAlphaCubed -
                                    6.0 * (1.0 - std::exp(-alpha)) * inverseAlphaFourth;
    return 0.25 - std::clamp(summitCollapseFraction, 0.0, 0.45) * collapseIntegral;
}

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

    const auto candidateCells = collectExpandedVoronoiNeighborhood(*surfaceGrid, touchedVoronoiCells);
    std::vector<std::uint32_t> activeFluidCells;
    activeFluidCells.reserve(candidateCells.size());
    for (const std::uint32_t candidateIndex : candidateCells) {
        const float fluidThickness = crustalSurface->emplacedSurfaceFluidThicknessMeters[candidateIndex];
        if (std::isfinite(fluidThickness) && fluidThickness > 1.0e-4f) {
            activeFluidCells.push_back(candidateIndex);
        }
    }
    if (activeFluidCells.empty()) {
        return false;
    }

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());
    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const double radiusSquared = radiusMeters * radiusMeters;

    std::vector<LocalizedFluidEdificeRecord> edifices;
    edifices.reserve(activeFluidCells.size());
    for (const std::uint32_t voronoiCell : activeFluidCells) {
        const auto cellFields = readRegionalCrustSourceCell(sourceView, ownedSpeciesLookup, voronoiCell);
        const double totalThicknessMeters = std::max(static_cast<double>(cellFields.emplacedFluidThicknessMeters), 0.0);
        const double cellAreaSquareMeters = radiusSquared * surfaceGrid->cellSolidAnglesSteradians[voronoiCell];
        const double viscosity = std::max(static_cast<double>(cellFields.surfaceFluidViscosityPascalSeconds), 1.0e-3);
        const double localizedVolumeCubicMeters =
            computeConstructibleLocalizedFluidVolumeCubicMeters(totalThicknessMeters, cellAreaSquareMeters, viscosity);
        if (!(localizedVolumeCubicMeters > 1.0)) {
            continue;
        }

        const auto stressFrame = evaluateVoronoiCellIntrinsicStressFrame(sourceView, ownedSpeciesLookup, voronoiCell);
        const core::Vector3Double conduitDirection =
            computePermeabilityWeightedConduitDirection(*surfaceGrid, crustalSurface, voronoiCell);

        core::Vector3Double projectedStrike = core::subtractVectors(
            stressFrame.principalStrikeUnit,
            core::scaleVector(conduitDirection,
                              core::computeDotProduct(stressFrame.principalStrikeUnit, conduitDirection)));
        const double strikeLength = core::computeVectorLength(projectedStrike);
        if (strikeLength > 1.0e-8) {
            projectedStrike = core::scaleVector(projectedStrike, 1.0 / strikeLength);
        } else {
            core::Vector3Double eastUnit{};
            core::Vector3Double northUnit{};
            core::computeGeographicEastNorthTangents(conduitDirection, eastUnit, northUnit);
            projectedStrike = eastUnit;
        }
        const core::Vector3Double projectedNormal = core::computeCrossProduct(conduitDirection, projectedStrike);

        const double targetSlope = computeTargetEdificeSlopeFromViscosity(viscosity);
        const double preliminaryRadiusMeters = std::clamp(
            std::cbrt(localizedVolumeCubicMeters / (std::numbers::pi * 0.24 * targetSlope)), 1'400.0, 10'500.0);
        const double preliminaryPeakMeters =
            localizedVolumeCubicMeters / (std::numbers::pi * 0.24 * preliminaryRadiusMeters * preliminaryRadiusMeters);
        const double summitCollapseFraction = 0.34 * (preliminaryPeakMeters / (preliminaryPeakMeters + 240.0));
        const double exactDiskIntegral = computeCompactEdificeDiskIntegral(summitCollapseFraction);
        const double equivalentRadiusMeters =
            std::clamp(std::cbrt(localizedVolumeCubicMeters / (std::numbers::pi * exactDiskIntegral * targetSlope)),
                       1'400.0, 10'500.0);
        const double elongationRatio = 1.0 + 0.65 * stressFrame.principalAnisotropy;
        const double sqrtElongation = std::sqrt(elongationRatio);
        const double semiAxisStrikeMeters = equivalentRadiusMeters * sqrtElongation;
        const double semiAxisNormalMeters = equivalentRadiusMeters / sqrtElongation;
        const double peakHeightScaleMeters = localizedVolumeCubicMeters / (std::numbers::pi * semiAxisStrikeMeters *
                                                                           semiAxisNormalMeters * exactDiskIntegral);

        const double maximumChordRatio = std::min((semiAxisStrikeMeters * 1.05) / radiusMeters, 1.4);
        edifices.push_back(LocalizedFluidEdificeRecord{
            .conduitDirection = conduitDirection,
            .strikeUnit = projectedStrike,
            .normalUnit = projectedNormal,
            .minimumDotProduct = 1.0 - 0.52 * maximumChordRatio * maximumChordRatio,
            .inverseSemiAxisStrike = 1.0 / semiAxisStrikeMeters,
            .inverseSemiAxisNormal = 1.0 / semiAxisNormalMeters,
            .peakHeightScaleMeters = peakHeightScaleMeters,
            .summitCollapseFraction = summitCollapseFraction,
            .densityKilogramsPerCubicMeter =
                std::max(static_cast<double>(cellFields.surfaceFluidDensityKilogramsPerCubicMeter), 100.0),
            .viscosityPascalSeconds = viscosity,
            .logViscosityPascalSeconds = std::log(viscosity),
        });
    }
    if (edifices.empty()) {
        return false;
    }

    runEdificeRowBands(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const core::Vector3Double pointDirection = cellUnitDirections[cellIndex];
                const double smearedLocalizedMeters =
                    std::max(static_cast<double>(tileInOut.emplacedFluidThicknessMeters[cellIndex]), 0.0);

                double localizedFluidMeters = 0.0;
                double weightedDensitySum = 0.0;
                double weightedLogViscositySum = 0.0;
                double lastViscosity = 100.0;
                std::uint32_t contributorCount = 0U;
                for (const auto& edifice : edifices) {
                    if (core::computeDotProduct(pointDirection, edifice.conduitDirection) < edifice.minimumDotProduct) {
                        continue;
                    }
                    const core::Vector3Double chordMeters = core::scaleVector(
                        core::subtractVectors(pointDirection, edifice.conduitDirection), radiusMeters);
                    const double normalizedStrike =
                        core::computeDotProduct(chordMeters, edifice.strikeUnit) * edifice.inverseSemiAxisStrike;
                    const double normalizedNormal =
                        core::computeDotProduct(chordMeters, edifice.normalUnit) * edifice.inverseSemiAxisNormal;
                    const double normalizedRadiusSquared =
                        normalizedStrike * normalizedStrike + normalizedNormal * normalizedNormal;
                    if (!(normalizedRadiusSquared < 1.0)) {
                        continue;
                    }
                    const double thicknessMeters =
                        edifice.peakHeightScaleMeters *
                        evaluateCompactEdificeRadialKernel(normalizedRadiusSquared, edifice.summitCollapseFraction);
                    if (thicknessMeters > 0.0) {
                        localizedFluidMeters += thicknessMeters;
                        weightedDensitySum += thicknessMeters * edifice.densityKilogramsPerCubicMeter;
                        weightedLogViscositySum += thicknessMeters * edifice.logViscosityPascalSeconds;
                        lastViscosity = edifice.viscosityPascalSeconds;
                        ++contributorCount;
                    }
                }

                tileInOut.elevationMeters[cellIndex] +=
                    static_cast<float>(localizedFluidMeters - smearedLocalizedMeters);
                tileInOut.emplacedFluidThicknessMeters[cellIndex] = static_cast<float>(localizedFluidMeters);
                if (localizedFluidMeters > 1.0e-4) {
                    kinematicInOut.fluidDensityKilogramsPerCubicMeter[cellIndex] =
                        static_cast<float>(weightedDensitySum / localizedFluidMeters);
                    kinematicInOut.fluidViscosityPascalSeconds[cellIndex] = static_cast<float>(
                        contributorCount == 1U ? lastViscosity
                                               : std::exp(weightedLogViscositySum / localizedFluidMeters));
                }
            }
        }
    });
    return true;
}

} // namespace derivean::engine::regionalCrustCascade
