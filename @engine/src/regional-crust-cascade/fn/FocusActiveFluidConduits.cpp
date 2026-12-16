#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateVoronoiCellStressFrame.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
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
                                         RegionalCrustTile& tileInOut, bool focusFluidTopography) {
    const auto* crustal = sourceView.crustalSurface;
    const auto* surfaceGrid = sourceView.surfaceGrid;
    if (crustal == nullptr || surfaceGrid == nullptr || touchedVoronoiCells.empty() ||
        cellUnitDirections.size() != totalCells ||
        crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size() != surfaceGrid->totalCellCount ||
        crustal->surfaceSkinTemperatureKelvin.size() != surfaceGrid->totalCellCount) {
        return;
    }

    // Check quickly if any touched cell has meaningful upward fluid heat flux above equilibrium.
    std::vector<std::uint32_t> activeConduitCells;
    for (const std::uint32_t voronoiCell : touchedVoronoiCells) {
        if (voronoiCell < crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size()) {
            const float heatFlux = crustal->surfaceFluidHeatFluxWattsPerSquareMeter[voronoiCell];
            if (std::isfinite(heatFlux) && heatFlux > 1.0e-2f) {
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

    std::vector<float> fourthPowerExcessKelvin(totalCells, 0.0f);
    bool anyActiveCellApplied = false;

    for (const std::uint32_t voronoiCell : activeConduitCells) {
        const double cellHeatFlux = static_cast<double>(crustal->surfaceFluidHeatFluxWattsPerSquareMeter[voronoiCell]);
        const double ambientSkinKelvin =
            std::max(static_cast<double>(crustal->surfaceSkinTemperatureKelvin[voronoiCell]), 50.0);

        double meltTemperatureKelvin = 1'350.0;
        double emissivity = 0.92;
        if (voronoiCell < crustal->layerPrimarySpeciesKeys[capLayer].size()) {
            const std::uint8_t speciesKey = crustal->layerPrimarySpeciesKeys[capLayer][voronoiCell];
            if (speciesKey < simulation::crustalSurface::maximumIndexedSpeciesKey &&
                ownedSpeciesLookup.equations[speciesKey] != nullptr) {
                const auto& equation = *ownedSpeciesLookup.equations[speciesKey];
                if (equation.solidus.referenceTemperatureKelvin > 100.0) {
                    meltTemperatureKelvin =
                        equation.solidus.referenceTemperatureKelvin + 0.35 * std::max(equation.meltingBandKelvin, 20.0);
                }
                emissivity = std::clamp(equation.surfaceThermalEmissivity, 0.2, 1.0);
            }
        }
        if (!(meltTemperatureKelvin > ambientSkinKelvin + 50.0)) {
            continue;
        }

        // Exact Stefan-Boltzmann active radiating area conserving cell-integrated thermal power P = q_fluid * A_cell.
        const double cellAreaSquareMeters = radiusSquared * surfaceGrid->cellSolidAnglesSteradians[voronoiCell];
        const double thermalPowerWatts = cellHeatFlux * cellAreaSquareMeters;
        const double excessFourthPower =
            computeFourthPower(meltTemperatureKelvin) - computeFourthPower(ambientSkinKelvin);
        const double activeRadiantFlux = emissivity * stefanBoltzmannConstant * std::max(excessFourthPower, 1.0);
        const double activeAreaSquareMeters =
            std::clamp(thermalPowerWatts / activeRadiantFlux, 0.0, cellAreaSquareMeters);
        if (!(activeAreaSquareMeters > 16.0)) {
            continue;
        }

        const core::Vector3Double conduitCenter =
            computePermeabilityWeightedConduitDirection(*surfaceGrid, crustal, voronoiCell);
        double conduitU = 0.0;
        double conduitV = 0.0;
        if (!projectUnitDirectionToFaceExtended(tileInOut.key.faceIndex, conduitCenter, conduitU, conduitV)) {
            continue;
        }

        // Elongated 3:1 strike-aligned fissure with Gaussian integral == pi * sigmaLength * sigmaWidth == A_active.
        const double sigmaLengthMeters = std::max(std::sqrt((3.0 * activeAreaSquareMeters) / std::numbers::pi), 12.0);
        const double sigmaWidthMeters = std::max(std::sqrt(activeAreaSquareMeters / (3.0 * std::numbers::pi)), 8.0);
        const double searchRadiusMeters = std::max(4.0 * sigmaLengthMeters, focusFluidTopography ? 3'200.0 : 0.0);
        const double coordinateRadius = (2.45 * searchRadiusMeters) / radiusMeters;
        const double centerColumn = (conduitU - tileOriginU) * inverseCellStep;
        const double centerRow = (conduitV - tileOriginV) * inverseCellStep;
        const double cellRadius = coordinateRadius * inverseCellStep + 2.0;
        const double maximumIndex = static_cast<double>(sideCells - 1U);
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
        const std::size_t sampleIndex = static_cast<std::size_t>(std::clamp(static_cast<int>(std::lround(centerRow)), 0,
                                                                            static_cast<int>(sideCells - 1U))) *
                                            sideCells +
                                        static_cast<std::size_t>(std::clamp(static_cast<int>(std::lround(centerColumn)),
                                                                            0, static_cast<int>(sideCells - 1U)));
        const double strikeU = -static_cast<double>(principalAxisV[sampleIndex]);
        const double strikeV = static_cast<double>(principalAxisU[sampleIndex]);
        const double normalU = static_cast<double>(principalAxisU[sampleIndex]);
        const double normalV = static_cast<double>(principalAxisV[sampleIndex]);

        const double cellFluidMeters =
            voronoiCell < crustal->emplacedSurfaceFluidThicknessMeters.size()
                ? std::max(static_cast<double>(crustal->emplacedSurfaceFluidThicknessMeters[voronoiCell]), 0.0)
                : 0.0;
        const double edificeScaleMeters = focusFluidTopography ? std::min(0.65 * cellFluidMeters, 140.0) : 0.0;
        const double edificeRadiusMeters = std::clamp(std::max(3.5 * sigmaLengthMeters, 900.0), 900.0, 2'800.0);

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
                const double normalizedSquared = (alongStrike * alongStrike) / (sigmaLengthMeters * sigmaLengthMeters) +
                                                 (acrossStrike * acrossStrike) / (sigmaWidthMeters * sigmaWidthMeters);
                if (normalizedSquared < 16.0) {
                    const double fissureWeight = std::exp(-normalizedSquared);
                    fourthPowerExcessKelvin[cellIndex] += static_cast<float>(excessFourthPower * fissureWeight);
                    anyActiveCellApplied = true;
                }
                if (edificeScaleMeters > 0.5) {
                    const double radialSquared = (offsetMetersU * offsetMetersU + offsetMetersV * offsetMetersV) /
                                                 (edificeRadiusMeters * edificeRadiusMeters);
                    if (radialSquared < 9.0) {
                        // Exact zero-mean Mexican-hat redistribution conserving fluid volume inside 3*R_edifice!
                        const double redistribution = (1.0 - 0.5 * radialSquared) * std::exp(-0.5 * radialSquared);
                        const float deltaFluid = static_cast<float>(edificeScaleMeters * redistribution);
                        tileInOut.elevationMeters[cellIndex] += deltaFluid;
                        if (tileInOut.emplacedFluidThicknessMeters.size() == totalCells) {
                            tileInOut.emplacedFluidThicknessMeters[cellIndex] =
                                std::max(0.0f, tileInOut.emplacedFluidThicknessMeters[cellIndex] + deltaFluid);
                        }
                    }
                }
            }
        }
    }

    if (!anyActiveCellApplied) {
        return;
    }

    tileInOut.radiantTemperatureOverrideKelvin.assign(totalCells, 0.0f);
    tileInOut.hasActiveFluidConduit = true;
    const double minimumAmbientFourth = computeFourthPower(260.0);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        if (fourthPowerExcessKelvin[cellIndex] > 1.0e5f) {
            const double effectiveKelvin =
                std::pow(minimumAmbientFourth + static_cast<double>(fourthPowerExcessKelvin[cellIndex]), 0.25);
            tileInOut.radiantTemperatureOverrideKelvin[cellIndex] = static_cast<float>(effectiveKelvin);
        }
    }
}

} // namespace derivean::engine::regionalCrustCascade
