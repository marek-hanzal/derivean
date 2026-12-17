#include "surface-relief/fn/ExtractAuthoritativeMoltenSurface.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "surface-flow/fn/EvaluateSurfaceFlowMixture.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {

std::vector<MantleColumnMoltenState> evaluateMantleColumnMoltenStates(
    const planetRun::Snapshot& snapshot, std::span<const simulation::thermodynamics::ComponentLaw> componentLaws) {
    std::vector<MantleColumnMoltenState> states;
    if (!snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->fields ||
        !snapshot.sample->matter->grid) {
        return states;
    }
    const auto& fields = *snapshot.sample->matter->fields;
    const auto& mantleGrid = *snapshot.sample->matter->grid;
    const std::uint32_t columnCount = mantleGrid.totalCellCount;
    if (columnCount == 0U || fields.radialLayerCount == 0U) {
        return states;
    }
    states.resize(columnCount);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t topCellIndex = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
        if (topCellIndex >= snapshot.material.size() || topCellIndex >= fields.outerRadiusMeters.size() ||
            topCellIndex >= fields.volumeCubicMeters.size() ||
            columnIndex >= mantleGrid.cellSolidAnglesSteradians.size()) {
            continue;
        }
        const auto& topState = snapshot.material[topCellIndex];
        const auto mixture = simulation::surfaceFlow::evaluateSurfaceFlowMixture(topState, componentLaws);
        if (!mixture || !std::isfinite(topState.temperatureKelvin) || !(topState.temperatureKelvin > 0.0)) {
            continue;
        }
        const double surfaceColumnAreaSquareMeters = world::radialFaceAreaSquareMeters(
            mantleGrid.cellSolidAnglesSteradians[columnIndex], fields.outerRadiusMeters[topCellIndex]);
        if (!std::isfinite(surfaceColumnAreaSquareMeters) || !(surfaceColumnAreaSquareMeters > 0.0)) {
            continue;
        }
        const double shellThicknessMeters =
            std::max(0.0, fields.volumeCubicMeters[topCellIndex] / surfaceColumnAreaSquareMeters);
        const double liquidVolumeFraction =
            mixture->totalVolumeCubicMeters > 0.0
                ? std::clamp(mixture->liquidVolumeCubicMeters / mixture->totalVolumeCubicMeters, 0.0, 1.0)
                : 0.0;
        const double percolationThreshold = std::clamp(mixture->meltPercolationThreshold, 0.05, 0.95);
        const double mobileMeltFraction =
            liquidVolumeFraction > percolationThreshold
                ? std::clamp((liquidVolumeFraction - percolationThreshold) / (1.0 - percolationThreshold), 0.0, 1.0)
                : 0.0;
        const double solidusKelvin = std::isfinite(mixture->firstMeltSolidusTemperatureKelvin) &&
                                             mixture->firstMeltSolidusTemperatureKelvin > 0.0
                                         ? mixture->firstMeltSolidusTemperatureKelvin
                                         : 0.0;
        const double liquidusKelvin =
            std::isfinite(mixture->liquidusTemperatureKelvin) && mixture->liquidusTemperatureKelvin > solidusKelvin
                ? mixture->liquidusTemperatureKelvin
                : 0.0;
        states[columnIndex] = MantleColumnMoltenState{
            .availableLiquidDepthMeters = static_cast<float>(mobileMeltFraction * shellThicknessMeters),
            .liquidMassFraction = static_cast<float>(
                mixture->totalMassKilograms > 0.0
                    ? std::clamp(mixture->liquidMassKilograms / mixture->totalMassKilograms, 0.0, 1.0)
                    : 0.0),
            .solidusTemperatureKelvin = static_cast<float>(solidusKelvin),
            .liquidusTemperatureKelvin = static_cast<float>(liquidusKelvin),
            .meltPercolationThreshold = static_cast<float>(percolationThreshold),
        };
    }
    return states;
}

} // namespace derivean::engine::surfaceExplorer
