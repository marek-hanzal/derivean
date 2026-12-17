#include "surface-relief/fn/ExtractAuthoritativeMoltenSurface.hpp"

#include "regional-crust-cascade/fn/ReadSurfaceCapMeltingWindow.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::surfaceExplorer {
namespace {

struct ResolvedMoltenCell {
    double mobileDepthMeters = 0.0;
    double liquidMassFraction = 0.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double meltPercolationThreshold = 0.40;
};

[[nodiscard]] bool isActivelyMolten(double skinTemperatureKelvin, const ResolvedMoltenCell& cell) noexcept {
    return cell.solidusTemperatureKelvin >= minimumSilicateMagmaSolidusKelvin &&
           cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin &&
           skinTemperatureKelvin > cell.solidusTemperatureKelvin &&
           cell.mobileDepthMeters > magmaCrustMinimumDepthMeters &&
           cell.liquidMassFraction > std::max(0.0, cell.meltPercolationThreshold - 0.02);
}

[[nodiscard]] ResolvedMoltenCell readCell(const AuthoritativeMoltenSurfaceFields& fields,
                                          std::uint32_t cellIndex) noexcept {
    return ResolvedMoltenCell{
        .mobileDepthMeters = fields.cellMobileFluidDepthMeters[cellIndex],
        .liquidMassFraction = fields.cellLiquidMassFractions[cellIndex],
        .solidusTemperatureKelvin = fields.cellSolidusTemperaturesKelvin[cellIndex],
        .liquidusTemperatureKelvin = fields.cellLiquidusTemperaturesKelvin[cellIndex],
        .meltPercolationThreshold = fields.cellMeltPercolationThresholds[cellIndex],
    };
}

void writeCell(AuthoritativeMoltenSurfaceFields& fields, std::uint32_t cellIndex,
               const ResolvedMoltenCell& cell) noexcept {
    fields.cellMobileFluidDepthMeters[cellIndex] = static_cast<float>(cell.mobileDepthMeters);
    fields.cellLiquidMassFractions[cellIndex] = static_cast<float>(std::clamp(cell.liquidMassFraction, 0.0, 1.0));
    fields.cellSolidusTemperaturesKelvin[cellIndex] = static_cast<float>(cell.solidusTemperatureKelvin);
    fields.cellLiquidusTemperaturesKelvin[cellIndex] = static_cast<float>(cell.liquidusTemperatureKelvin);
    fields.cellMeltPercolationThresholds[cellIndex] =
        static_cast<float>(std::clamp(cell.meltPercolationThreshold, 0.05, 0.95));
}

void mergePendingMobileFluidCells(const simulation::crustalSurface::CrustalSurfaceState& crustalSurface,
                                  std::span<const double> cellSurfaceTemperaturesKelvin, std::uint32_t cellCount,
                                  AuthoritativeMoltenSurfaceFields& fieldsInOut) noexcept {
    for (const auto& pendingCell : crustalSurface.pendingMobileSurfaceFluid.cells) {
        if (pendingCell.cellIndex >= cellCount || !(pendingCell.thicknessMeters > magmaCrustMinimumDepthMeters) ||
            !(pendingCell.solidusTemperatureKelvin > 0.0) ||
            !(pendingCell.liquidusTemperatureKelvin > pendingCell.solidusTemperatureKelvin)) {
            continue;
        }
        const std::uint32_t cellIndex = pendingCell.cellIndex;
        const ResolvedMoltenCell current = readCell(fieldsInOut, cellIndex);
        if (pendingCell.thicknessMeters >= current.mobileDepthMeters ||
            !isActivelyMolten(cellSurfaceTemperaturesKelvin[cellIndex], current)) {
            const double span =
                std::max(pendingCell.liquidusTemperatureKelvin - pendingCell.solidusTemperatureKelvin, 20.0);
            writeCell(fieldsInOut, cellIndex,
                      ResolvedMoltenCell{
                          .mobileDepthMeters = pendingCell.thicknessMeters,
                          .liquidMassFraction = std::clamp(
                              (pendingCell.temperatureKelvin - pendingCell.solidusTemperatureKelvin) / span, 0.0, 1.0),
                          .solidusTemperatureKelvin = pendingCell.solidusTemperatureKelvin,
                          .liquidusTemperatureKelvin = pendingCell.liquidusTemperatureKelvin,
                          .meltPercolationThreshold = std::clamp(1.0 - pendingCell.lockupCrystalFraction, 0.05, 0.95),
                      });
        }
    }
}

} // namespace

AuthoritativeMoltenSurfaceFields extractAuthoritativeMoltenSurfaceFields(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const double> cellSurfaceTemperaturesKelvin,
    std::span<const MantleColumnMoltenState> mantleStates,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping* mapping,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface,
    const simulation::crustalSurface::SpeciesPropertyLookup* speciesLookup) {
    AuthoritativeMoltenSurfaceFields fields{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || cellSurfaceTemperaturesKelvin.size() != cellCount) {
        return fields;
    }

    fields.cellMobileFluidDepthMeters.assign(cellCount, 0.0f);
    fields.cellLiquidMassFractions.assign(cellCount, 0.0f);
    fields.cellSolidusTemperaturesKelvin.assign(cellCount, 0.0f);
    fields.cellLiquidusTemperaturesKelvin.assign(cellCount, 0.0f);
    fields.cellMeltPercolationThresholds.assign(cellCount, 0.40f);
    fields.cellHasNearbyMoltenFluid.assign(cellCount, 0U);

    const bool canInterpolateMantle = mapping != nullptr && mapping->surfaceCellCount == cellCount &&
                                      mapping->barycentricMantleColumns.size() == cellCount &&
                                      mapping->barycentricMantleWeights.size() == cellCount && !mantleStates.empty();
    const bool directMantle = mapping == nullptr && mantleStates.size() == cellCount;
    const bool hasEmplacedFluid =
        crustalSurface != nullptr && crustalSurface->emplacedSurfaceFluidThicknessMeters.size() == cellCount;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        ResolvedMoltenCell resolved{};
        if (canInterpolateMantle) {
            const auto& columns = mapping->barycentricMantleColumns[cellIndex];
            const auto& weights = mapping->barycentricMantleWeights[cellIndex];
            double validWeight = 0.0;
            double weightedSolidus = 0.0;
            double weightedLiquidus = 0.0;
            double weightedPercolation = 0.0;
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const std::uint32_t mantleColumn = columns[corner];
                const double weight = weights[corner];
                if (mantleColumn >= mantleStates.size() || !(weight > 0.0)) {
                    continue;
                }
                const auto& state = mantleStates[mantleColumn];
                resolved.mobileDepthMeters += weight * static_cast<double>(state.availableLiquidDepthMeters);
                resolved.liquidMassFraction += weight * static_cast<double>(state.liquidMassFraction);
                if (state.solidusTemperatureKelvin > 0.0f &&
                    state.liquidusTemperatureKelvin > state.solidusTemperatureKelvin) {
                    weightedSolidus += weight * static_cast<double>(state.solidusTemperatureKelvin);
                    weightedLiquidus += weight * static_cast<double>(state.liquidusTemperatureKelvin);
                    weightedPercolation += weight * static_cast<double>(state.meltPercolationThreshold);
                    validWeight += weight;
                }
            }
            if (validWeight > 1.0e-6) {
                resolved.solidusTemperatureKelvin = weightedSolidus / validWeight;
                resolved.liquidusTemperatureKelvin = weightedLiquidus / validWeight;
                resolved.meltPercolationThreshold = weightedPercolation / validWeight;
            }
        } else if (directMantle) {
            const auto& state = mantleStates[cellIndex];
            resolved = ResolvedMoltenCell{
                .mobileDepthMeters = state.availableLiquidDepthMeters,
                .liquidMassFraction = state.liquidMassFraction,
                .solidusTemperatureKelvin = state.solidusTemperatureKelvin,
                .liquidusTemperatureKelvin = state.liquidusTemperatureKelvin,
                .meltPercolationThreshold = state.meltPercolationThreshold,
            };
        }

        const double skinTemperatureKelvin = cellSurfaceTemperaturesKelvin[cellIndex];
        if (hasEmplacedFluid && speciesLookup != nullptr) {
            const double emplacedThickness =
                std::max(0.0, static_cast<double>(crustalSurface->emplacedSurfaceFluidThicknessMeters[cellIndex]));
            if (emplacedThickness > magmaCrustMinimumDepthMeters) {
                const auto capWindow =
                    regionalCrustCascade::readSurfaceCapMeltingWindowKelvin(crustalSurface, *speciesLookup, cellIndex);
                if (skinTemperatureKelvin > capWindow.solidusKelvin &&
                    capWindow.liquidusKelvin > capWindow.solidusKelvin) {
                    const double span = std::max(capWindow.liquidusKelvin - capWindow.solidusKelvin, 20.0);
                    const double capLiquidFraction =
                        std::clamp((skinTemperatureKelvin - capWindow.solidusKelvin) / span, 0.0, 1.0);
                    if (!isActivelyMolten(skinTemperatureKelvin, resolved) ||
                        emplacedThickness > resolved.mobileDepthMeters) {
                        resolved.mobileDepthMeters = std::max(resolved.mobileDepthMeters, emplacedThickness);
                        resolved.liquidMassFraction = std::max(resolved.liquidMassFraction, capLiquidFraction);
                        resolved.solidusTemperatureKelvin = capWindow.solidusKelvin;
                        resolved.liquidusTemperatureKelvin = capWindow.liquidusKelvin;
                        const auto& capKeys =
                            crustalSurface->layerPrimarySpeciesKeys[simulation::crustalSurface::surfaceCapLayerIndex];
                        const std::uint8_t primaryKey = cellIndex < capKeys.size() ? capKeys[cellIndex] : 0U;
                        double capPercolation = 0.40;
                        if (primaryKey != 0U) {
                            const auto laws = simulation::thermodynamics::defaultComponentLaws();
                            if (const auto* equation =
                                    simulation::thermodynamics::findMaterialEquationOfState(laws, primaryKey);
                                equation != nullptr && equation->meltPercolationThreshold > 0.05 &&
                                equation->meltPercolationThreshold < 0.95) {
                                capPercolation = equation->meltPercolationThreshold;
                            }
                        }
                        resolved.meltPercolationThreshold = capPercolation;
                    }
                }
            }
        }
        writeCell(fields, cellIndex, resolved);
    }

    if (crustalSurface != nullptr) {
        mergePendingMobileFluidCells(*crustalSurface, cellSurfaceTemperaturesKelvin, cellCount, fields);
    }

    bool anyActiveMolten = false;
    const bool hasNeighbors =
        surfaceGrid.cellPolygonVertexCounts.size() == cellCount && surfaceGrid.cellNeighborIndices.size() == cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!isActivelyMolten(cellSurfaceTemperaturesKelvin[cellIndex], readCell(fields, cellIndex))) {
            continue;
        }
        anyActiveMolten = true;
        fields.cellHasNearbyMoltenFluid[cellIndex] = 1U;
        if (!hasNeighbors) {
            continue;
        }
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborCell = surfaceGrid.cellNeighborIndices[cellIndex][slot];
            if (neighborCell < cellCount) {
                fields.cellHasNearbyMoltenFluid[neighborCell] = 1U;
                if (!(fields.cellSolidusTemperaturesKelvin[neighborCell] > 0.0f) ||
                    !(fields.cellLiquidusTemperaturesKelvin[neighborCell] >
                      fields.cellSolidusTemperaturesKelvin[neighborCell])) {
                    fields.cellSolidusTemperaturesKelvin[neighborCell] =
                        fields.cellSolidusTemperaturesKelvin[cellIndex];
                    fields.cellLiquidusTemperaturesKelvin[neighborCell] =
                        fields.cellLiquidusTemperaturesKelvin[cellIndex];
                    fields.cellMeltPercolationThresholds[neighborCell] =
                        fields.cellMeltPercolationThresholds[cellIndex];
                }
            }
        }
    }

    if (!anyActiveMolten) {
        return AuthoritativeMoltenSurfaceFields{};
    }
    fields.hasAnyMoltenSurface = true;
    return fields;
}

} // namespace derivean::engine::surfaceExplorer
