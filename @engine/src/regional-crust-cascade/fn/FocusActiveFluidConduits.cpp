// Cohesive single-owner continuous Stefan-Boltzmann thermal conduit pass (~253 lines): resolves per-cell active
// thermal power, discrete footprint normalization, and radiant temperature overrides with zero topography modification.
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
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

constexpr double stefanBoltzmannConstant = 5.670374419e-8;
constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr double gaussianCutoffNormalizedSquared = 16.0;

[[nodiscard]] double computeFourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

} // namespace

void applyActiveFluidConduitLocalization(const RegionalCrustSourceView& sourceView,
                                         std::span<const core::Vector3Double> cellUnitDirections,
                                         std::span<const std::uint32_t> touchedVoronoiCells,
                                         std::span<const float> cellSpacingMetersU,
                                         std::span<const float> cellSpacingMetersV,
                                         std::span<const float> principalAxisU, std::span<const float> principalAxisV,
                                         RegionalCrustTile& tileInOut) {
    const auto* crustal = sourceView.crustalSurface;
    const auto* surfaceGrid = sourceView.surfaceGrid;
    if (crustal == nullptr || surfaceGrid == nullptr || touchedVoronoiCells.empty() ||
        cellUnitDirections.size() != totalCells ||
        crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size() != surfaceGrid->totalCellCount ||
        crustal->surfaceSkinTemperatureKelvin.size() != surfaceGrid->totalCellCount) {
        return;
    }

    const auto candidateCells = collectExpandedVoronoiNeighborhood(*surfaceGrid, touchedVoronoiCells);
    std::vector<std::uint32_t> activeConduitCells;
    activeConduitCells.reserve(candidateCells.size());
    for (const std::uint32_t voronoiCell : candidateCells) {
        if (voronoiCell < crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size()) {
            const float heatFlux = crustal->surfaceFluidHeatFluxWattsPerSquareMeter[voronoiCell];
            if (std::isfinite(heatFlux) && heatFlux > 0.0f) {
                activeConduitCells.push_back(voronoiCell);
            }
        }
    }
    if (activeConduitCells.empty()) {
        return;
    }

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());

    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const double radiusSquared = radiusMeters * radiusMeters;
    const std::uint32_t capLayer = simulation::crustalSurface::surfaceCapLayerIndex;
    const double tileOriginU = computeTileCellCoordinate(tileInOut.key.tileX, tileInOut.faceGridResolution, 0U);
    const double tileOriginV = computeTileCellCoordinate(tileInOut.key.tileY, tileInOut.faceGridResolution, 0U);
    const double cellStep =
        2.0 / (static_cast<double>(tileInOut.faceGridResolution) * static_cast<double>(regionalTileCoreSideCells));
    const double inverseCellStep = 1.0 / cellStep;
    const double truncatedIntegralFactor = 1.0 - std::exp(-gaussianCutoffNormalizedSquared);

    std::vector<double> fourthPowerExcessKelvin(totalCells, 0.0);
    std::vector<double> weightedAmbientFourthKelvin(totalCells, 0.0);
    bool anyActiveCellApplied = false;

    for (const std::uint32_t voronoiCell : activeConduitCells) {
        const double cellHeatFlux = static_cast<double>(crustal->surfaceFluidHeatFluxWattsPerSquareMeter[voronoiCell]);
        const double ambientSkinKelvin =
            std::max(static_cast<double>(crustal->surfaceSkinTemperatureKelvin[voronoiCell]), 50.0);
        const double ambientFourthPower = computeFourthPower(ambientSkinKelvin);

        const auto thermalProperties = simulation::crustalSurface::computeLayerThermalProperties(
            *crustal, ownedSpeciesLookup, capLayer, voronoiCell);
        const double emissivity = std::clamp(thermalProperties.thermalEmissivity, 0.2, 1.0);

        double meltTemperatureKelvin = 1'350.0;
        if (voronoiCell < crustal->layerPrimarySpeciesKeys[capLayer].size()) {
            const std::uint8_t speciesKey = crustal->layerPrimarySpeciesKeys[capLayer][voronoiCell];
            if (speciesKey < simulation::crustalSurface::maximumIndexedSpeciesKey &&
                ownedSpeciesLookup.equations[speciesKey] != nullptr) {
                const auto& equation = *ownedSpeciesLookup.equations[speciesKey];
                if (equation.solidus.referenceTemperatureKelvin > 100.0) {
                    meltTemperatureKelvin =
                        equation.solidus.referenceTemperatureKelvin + 0.35 * std::max(equation.meltingBandKelvin, 20.0);
                }
            }
        }
        if (!(meltTemperatureKelvin > ambientSkinKelvin + 1.0)) {
            continue;
        }

        const double cellAreaSquareMeters = radiusSquared * surfaceGrid->cellSolidAnglesSteradians[voronoiCell];
        const double thermalPowerWatts = cellHeatFlux * cellAreaSquareMeters;
        if (!(thermalPowerWatts > 0.0)) {
            continue;
        }
        const double meltExcessFourthPower =
            std::max(computeFourthPower(meltTemperatureKelvin) - ambientFourthPower, 1.0);
        const double meltRadiantFlux = emissivity * stefanBoltzmannConstant * meltExcessFourthPower;
        const double idealAreaSquareMeters = std::clamp(thermalPowerWatts / meltRadiantFlux, 0.0, cellAreaSquareMeters);

        const core::Vector3Double conduitCenter =
            computePermeabilityWeightedConduitDirection(*surfaceGrid, crustal, voronoiCell);
        double conduitU = 0.0;
        double conduitV = 0.0;
        if (!projectUnitDirectionToFaceExtended(tileInOut.key.faceIndex, conduitCenter, conduitU, conduitV)) {
            continue;
        }

        const double centerColumn = (conduitU - tileOriginU) * inverseCellStep;
        const double centerRow = (conduitV - tileOriginV) * inverseCellStep;
        const double maximumIndex = static_cast<double>(sideCells - 1U);
        const std::size_t sampleIndex = static_cast<std::size_t>(std::clamp(static_cast<int>(std::lround(centerRow)), 0,
                                                                            static_cast<int>(sideCells - 1U))) *
                                            sideCells +
                                        static_cast<std::size_t>(std::clamp(static_cast<int>(std::lround(centerColumn)),
                                                                            0, static_cast<int>(sideCells - 1U)));

        // Keep Gaussian width resolved on the tile grid (>= 1.25 * cellSpacing) so discrete cell-area summation
        // conserves radiated power to < 0.1% even under half-cell shifts and ramps continuously down to 0.0 W/m^2.
        const double localCellSpacingMeters = 0.5 * (static_cast<double>(cellSpacingMetersU[sampleIndex]) +
                                                     static_cast<double>(cellSpacingMetersV[sampleIndex]));
        const double minimumSigmaWidthMeters = std::max(1.25 * localCellSpacingMeters, 8.0);
        const double minimumSigmaLengthMeters = std::max(2.0 * localCellSpacingMeters, 12.0);
        const double sigmaLengthMeters =
            std::max(std::sqrt((3.0 * idealAreaSquareMeters) / std::numbers::pi), minimumSigmaLengthMeters);
        const double sigmaWidthMeters =
            std::max(std::sqrt(idealAreaSquareMeters / (3.0 * std::numbers::pi)), minimumSigmaWidthMeters);

        const double searchRadiusMeters = 4.0 * sigmaLengthMeters;
        const double coordinateRadius = (2.45 * searchRadiusMeters) / radiusMeters;
        const double cellRadius = coordinateRadius * inverseCellStep + 2.0;
        if (centerColumn + cellRadius < 0.0 || centerColumn - cellRadius > maximumIndex ||
            centerRow + cellRadius < 0.0 || centerRow - cellRadius > maximumIndex) {
            continue;
        }

        const std::uint32_t minimumColumn =
            static_cast<std::uint32_t>(std::max(0.0, std::floor(centerColumn - cellRadius)));
        const std::uint32_t maximumColumn =
            static_cast<std::uint32_t>(std::min(maximumIndex, std::ceil(centerColumn + cellRadius)));
        const std::uint32_t minimumRow = static_cast<std::uint32_t>(std::max(0.0, std::floor(centerRow - cellRadius)));
        const std::uint32_t maximumRow =
            static_cast<std::uint32_t>(std::min(maximumIndex, std::ceil(centerRow + cellRadius)));

        const double strikeU = -static_cast<double>(principalAxisV[sampleIndex]);
        const double strikeV = static_cast<double>(principalAxisU[sampleIndex]);
        const double normalU = static_cast<double>(principalAxisU[sampleIndex]);
        const double normalV = static_cast<double>(principalAxisV[sampleIndex]);
        const double inverseSigmaLengthSquared = 1.0 / (sigmaLengthMeters * sigmaLengthMeters);
        const double inverseSigmaWidthSquared = 1.0 / (sigmaWidthMeters * sigmaWidthMeters);

        const bool footprintFullyInsideTile =
            (centerColumn - cellRadius >= 0.0) && (centerColumn + cellRadius <= maximumIndex) &&
            (centerRow - cellRadius >= 0.0) && (centerRow + cellRadius <= maximumIndex);

        double discreteWeightedAreaSquareMeters = 0.0;
        if (footprintFullyInsideTile) {
            for (std::uint32_t row = minimumRow; row <= maximumRow; ++row) {
                const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
                for (std::uint32_t column = minimumColumn; column <= maximumColumn; ++column) {
                    const std::size_t cellIndex = rowOffset + column;
                    const double spacingU = static_cast<double>(cellSpacingMetersU[cellIndex]);
                    const double spacingV = static_cast<double>(cellSpacingMetersV[cellIndex]);
                    const double offsetMetersU = (static_cast<double>(column) - centerColumn) * spacingU;
                    const double offsetMetersV = (static_cast<double>(row) - centerRow) * spacingV;
                    const double alongStrike = offsetMetersU * strikeU + offsetMetersV * strikeV;
                    const double acrossStrike = offsetMetersU * normalU + offsetMetersV * normalV;
                    const double normalizedSquared = alongStrike * alongStrike * inverseSigmaLengthSquared +
                                                     acrossStrike * acrossStrike * inverseSigmaWidthSquared;
                    if (normalizedSquared < gaussianCutoffNormalizedSquared) {
                        discreteWeightedAreaSquareMeters += std::exp(-normalizedSquared) * (spacingU * spacingV);
                    }
                }
            }
        }

        const double analyticalAreaSquareMeters =
            std::numbers::pi * sigmaLengthMeters * sigmaWidthMeters * truncatedIntegralFactor;
        const double effectiveAreaSquareMeters = (footprintFullyInsideTile && discreteWeightedAreaSquareMeters > 0.0)
                                                     ? discreteWeightedAreaSquareMeters
                                                     : analyticalAreaSquareMeters;

        if (!(effectiveAreaSquareMeters > 1.0e-6)) {
            const double singleCellArea = static_cast<double>(cellSpacingMetersU[sampleIndex]) *
                                          static_cast<double>(cellSpacingMetersV[sampleIndex]);
            const double uniformExcessFourth =
                thermalPowerWatts / (emissivity * stefanBoltzmannConstant * std::max(singleCellArea, 1.0));
            fourthPowerExcessKelvin[sampleIndex] += uniformExcessFourth;
            weightedAmbientFourthKelvin[sampleIndex] += uniformExcessFourth * ambientFourthPower;
            anyActiveCellApplied = true;
            continue;
        }

        const double amplitudeFourthPower =
            thermalPowerWatts / (emissivity * stefanBoltzmannConstant * effectiveAreaSquareMeters);

        for (std::uint32_t row = minimumRow; row <= maximumRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = minimumColumn; column <= maximumColumn; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const double offsetMetersU =
                    (static_cast<double>(column) - centerColumn) * static_cast<double>(cellSpacingMetersU[cellIndex]);
                const double offsetMetersV =
                    (static_cast<double>(row) - centerRow) * static_cast<double>(cellSpacingMetersV[cellIndex]);
                const double alongStrike = offsetMetersU * strikeU + offsetMetersV * strikeV;
                const double acrossStrike = offsetMetersU * normalU + offsetMetersV * normalV;
                const double normalizedSquared = alongStrike * alongStrike * inverseSigmaLengthSquared +
                                                 acrossStrike * acrossStrike * inverseSigmaWidthSquared;
                if (normalizedSquared < gaussianCutoffNormalizedSquared) {
                    const double cellExcessFourth = amplitudeFourthPower * std::exp(-normalizedSquared);
                    fourthPowerExcessKelvin[cellIndex] += cellExcessFourth;
                    weightedAmbientFourthKelvin[cellIndex] += cellExcessFourth * ambientFourthPower;
                    anyActiveCellApplied = true;
                }
            }
        }
    }

    if (!anyActiveCellApplied) {
        return;
    }

    tileInOut.radiantTemperatureOverrideKelvin.assign(totalCells, 0.0f);
    tileInOut.hasActiveFluidConduit = true;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double excessFourth = fourthPowerExcessKelvin[cellIndex];
        if (excessFourth > 1.0e-3) {
            const double ambientFourth = weightedAmbientFourthKelvin[cellIndex] / excessFourth;
            tileInOut.radiantTemperatureOverrideKelvin[cellIndex] =
                static_cast<float>(std::pow(ambientFourth + excessFourth, 0.25));
        }
    }
}

} // namespace derivean::engine::regionalCrustCascade
