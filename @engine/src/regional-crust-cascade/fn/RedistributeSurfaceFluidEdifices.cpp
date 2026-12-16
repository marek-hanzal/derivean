// Cohesive single-owner excess-only strike-aligned fissure conduit injector (~263 lines): computes compact fissure
// integrals, filters localized mobile excess above regional flood-sheet baselines, and updates tile fluid state.
#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateVoronoiCellStressFrame.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RegionalVoronoiNeighborhoodHelpers.hpp"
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
constexpr double axialCleftDecayRate = 10.0;
constexpr double strikeProfileIntegral = 16.0 / 15.0;

struct LocalizedFissureConduitRecord {
    core::Vector3Double conduitDirection{1.0, 0.0, 0.0};
    core::Vector3Double strikeUnit{0.0, 1.0, 0.0};
    core::Vector3Double normalUnit{0.0, 0.0, 1.0};
    double minimumDotProduct = 1.0;
    double inverseSemiAxisStrike = 1.0;
    double inverseSemiAxisNormal = 1.0;
    double peakHeightScaleMeters = 0.0;
    double axialCleftFraction = 0.0;
    double densityKilogramsPerCubicMeter = 2'950.0;
    double viscosityPascalSeconds = 100.0;
    double logViscosityPascalSeconds = 4.605170185988092;
};

template <typename Body> void runFissureRowBands(std::uint32_t rowCount, core::WorkQueue* workQueue, Body&& body) {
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

[[nodiscard]] double computeAxialCleftGaussianIntegral() noexcept {
    constexpr int sampleCount = 64;
    constexpr double step = 1.0 / static_cast<double>(sampleCount);
    double sum = 0.0;
    for (int index = 0; index < sampleCount; ++index) {
        const double coordinate = (static_cast<double>(index) + 0.5) * step;
        const double coordinateSquared = coordinate * coordinate;
        const double envelope = 1.0 - coordinateSquared;
        sum += envelope * envelope * std::exp(-axialCleftDecayRate * coordinateSquared);
    }
    return 2.0 * step * sum;
}

} // namespace

double evaluateCompactFissureConduitKernel(double normalizedStrike, double normalizedNormal,
                                           double axialCleftFraction) noexcept {
    const double strikeSquared = normalizedStrike * normalizedStrike;
    const double normalSquared = normalizedNormal * normalizedNormal;
    if (!(strikeSquared < 1.0) || !(normalSquared < 1.0)) {
        return 0.0;
    }
    const double strikeEnvelope = 1.0 - strikeSquared;
    const double normalEnvelope = 1.0 - normalSquared;
    const double clampedCleft = std::clamp(axialCleftFraction, 0.0, 0.45);
    const double cleftFactor = 1.0 - clampedCleft * std::exp(-axialCleftDecayRate * normalSquared);
    return (strikeEnvelope * strikeEnvelope) * (normalEnvelope * normalEnvelope) * cleftFactor;
}

double computeCompactFissureConduitIntegral(double axialCleftFraction) noexcept {
    static const double cachedGaussianIntegral = computeAxialCleftGaussianIntegral();
    const double clampedCleft = std::clamp(axialCleftFraction, 0.0, 0.45);
    const double normalIntegral = strikeProfileIntegral - clampedCleft * cachedGaussianIntegral;
    return strikeProfileIntegral * normalIntegral;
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

    std::vector<LocalizedFissureConduitRecord> conduits;
    conduits.reserve(excessFluidCells.size());
    for (const auto& [voronoiCell, excessThicknessMeters] : excessFluidCells) {
        const auto cellFields = readRegionalCrustSourceCell(sourceView, ownedSpeciesLookup, voronoiCell);
        const double cellAreaSquareMeters = radiusSquared * surfaceGrid->cellSolidAnglesSteradians[voronoiCell];
        const double viscosity = std::max(static_cast<double>(cellFields.surfaceFluidViscosityPascalSeconds), 1.0e-3);
        const double localizedVolumeCubicMeters =
            computeConstructibleLocalizedFluidVolumeCubicMeters(excessThicknessMeters, cellAreaSquareMeters, viscosity);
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

        // Inject conserved excess volume along a narrow stress-aligned fracture fissure (NOT a broad oval pillow), so
        // subsequent conservative gravity-current steps flow lava downhill along real valleys & fault scarps.
        const double targetSlope = computeTargetEdificeSlopeFromViscosity(viscosity);
        const double preliminaryRadiusMeters =
            std::clamp(std::cbrt(localizedVolumeCubicMeters / (strikeProfileIntegral * targetSlope)), 750.0, 4'800.0);
        const double preliminaryPeakMeters =
            localizedVolumeCubicMeters / (strikeProfileIntegral * preliminaryRadiusMeters * preliminaryRadiusMeters);
        const double axialCleftFraction = 0.36 * (preliminaryPeakMeters / (preliminaryPeakMeters + 180.0));
        const double exactIntegral = computeCompactFissureConduitIntegral(axialCleftFraction);
        const double equivalentRadiusMeters =
            std::clamp(std::cbrt(localizedVolumeCubicMeters / (exactIntegral * targetSlope)), 750.0, 4'800.0);
        const double elongationRatio = 3.2 + 2.0 * stressFrame.principalAnisotropy;
        const double sqrtElongation = std::sqrt(elongationRatio);
        double semiAxisStrikeMeters = std::clamp(equivalentRadiusMeters * sqrtElongation, 1'600.0, 5'800.0);
        double semiAxisNormalMeters = std::clamp(equivalentRadiusMeters / sqrtElongation, 620.0, 2'200.0);
        double peakHeightScaleMeters =
            localizedVolumeCubicMeters / (semiAxisStrikeMeters * semiAxisNormalMeters * exactIntegral);
        constexpr double maximumConduitPeakMeters = 1'050.0;
        if (peakHeightScaleMeters > maximumConduitPeakMeters) {
            const double widthExpansion = std::sqrt(peakHeightScaleMeters / maximumConduitPeakMeters);
            semiAxisStrikeMeters *= widthExpansion;
            semiAxisNormalMeters *= widthExpansion;
            peakHeightScaleMeters =
                localizedVolumeCubicMeters / (semiAxisStrikeMeters * semiAxisNormalMeters * exactIntegral);
        }

        const double boundingRadiusMeters = std::hypot(semiAxisStrikeMeters, semiAxisNormalMeters);
        const double maximumChordRatio = std::min((boundingRadiusMeters * 1.05) / radiusMeters, 1.4);
        conduits.push_back(LocalizedFissureConduitRecord{
            .conduitDirection = conduitDirection,
            .strikeUnit = projectedStrike,
            .normalUnit = projectedNormal,
            .minimumDotProduct = 1.0 - 0.52 * maximumChordRatio * maximumChordRatio,
            .inverseSemiAxisStrike = 1.0 / semiAxisStrikeMeters,
            .inverseSemiAxisNormal = 1.0 / semiAxisNormalMeters,
            .peakHeightScaleMeters = peakHeightScaleMeters,
            .axialCleftFraction = axialCleftFraction,
            .densityKilogramsPerCubicMeter =
                std::max(static_cast<double>(cellFields.surfaceFluidDensityKilogramsPerCubicMeter), 100.0),
            .viscosityPascalSeconds = viscosity,
            .logViscosityPascalSeconds = std::log(viscosity),
        });
    }
    if (conduits.empty()) {
        return false;
    }

    runFissureRowBands(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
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
                for (const auto& conduit : conduits) {
                    if (core::computeDotProduct(pointDirection, conduit.conduitDirection) < conduit.minimumDotProduct) {
                        continue;
                    }
                    const core::Vector3Double chordMeters = core::scaleVector(
                        core::subtractVectors(pointDirection, conduit.conduitDirection), radiusMeters);
                    const double normalizedStrike =
                        core::computeDotProduct(chordMeters, conduit.strikeUnit) * conduit.inverseSemiAxisStrike;
                    if (!(normalizedStrike * normalizedStrike < 1.0)) {
                        continue;
                    }
                    const double normalizedNormal =
                        core::computeDotProduct(chordMeters, conduit.normalUnit) * conduit.inverseSemiAxisNormal;
                    if (!(normalizedNormal * normalizedNormal < 1.0)) {
                        continue;
                    }
                    const double thicknessMeters = conduit.peakHeightScaleMeters *
                                                   evaluateCompactFissureConduitKernel(
                                                       normalizedStrike, normalizedNormal, conduit.axialCleftFraction);
                    if (thicknessMeters > 0.0) {
                        localizedFluidMeters += thicknessMeters;
                        weightedDensitySum += thicknessMeters * conduit.densityKilogramsPerCubicMeter;
                        weightedLogViscositySum += thicknessMeters * conduit.logViscosityPascalSeconds;
                        lastViscosity = conduit.viscosityPascalSeconds;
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
