#pragma once

#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyPlanetState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::planetaryIsostasy {

[[nodiscard]] inline std::size_t resolveHypsometricBinIndex(double elevationMeters) noexcept {
    if (!std::isfinite(elevationMeters)) {
        return hypsometricHistogramBinCount / 2U;
    }
    const double offsetBins =
        std::floor((elevationMeters - hypsometricHistogramMinimumMeters) / hypsometricHistogramBinWidthMeters);
    const double clampedBins = std::clamp(offsetBins, 0.0, static_cast<double>(hypsometricHistogramBinCount - 1U));
    return static_cast<std::size_t>(clampedBins);
}

[[nodiscard]] inline double computeModalElevationFromHistogram(
    const std::array<double, hypsometricHistogramBinCount>& areas, double fallbackElevationMeters) noexcept {
    std::size_t peakBinIndex = 0U;
    double peakArea = 0.0;
    for (std::size_t binIndex = 0U; binIndex < hypsometricHistogramBinCount; ++binIndex) {
        if (areas[binIndex] > peakArea) {
            peakArea = areas[binIndex];
            peakBinIndex = binIndex;
        }
    }
    if (peakArea <= 0.0) {
        return fallbackElevationMeters;
    }
    return hypsometricHistogramMinimumMeters +
           (static_cast<double>(peakBinIndex) + 0.5) * hypsometricHistogramBinWidthMeters;
}

inline void summarizePlanetaryIsostasyState(const sphere::VoronoiSphereGrid& grid,
                                            const crustEvolution::CrustPlanetState& crustState,
                                            PlanetaryIsostasyPlanetState& state) noexcept {
    const std::size_t cellCount = state.cells.size();
    if (cellCount == 0U || grid.totalSurfaceAreaSquareMeters <= 0.0 || grid.cellAreasSquareMeters.size() != cellCount) {
        return;
    }
    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;
    const bool hasCrustCells = crustState.cells.size() == cellCount;

    double minimumElevation = state.cells.front().surfaceElevationMeters;
    double maximumElevation = minimumElevation;
    double elevationAreaSum = 0.0;
    double oceanicElevationAreaSum = 0.0;
    double oceanicAreaSum = 0.0;
    double continentalElevationAreaSum = 0.0;
    double continentalAreaSum = 0.0;
    double mohoDepthAreaSum = 0.0;
    double maximumMohoDepth = 0.0;
    double maximumDisequilibrium = 0.0;
    std::array<double, hypsometricHistogramBinCount> totalBinAreas{};
    std::array<double, hypsometricHistogramBinCount> oceanicBinAreas{};
    std::array<double, hypsometricHistogramBinCount> continentalBinAreas{};

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const auto& cell = state.cells[cellIndex];
        const double elevation = cell.surfaceElevationMeters;
        minimumElevation = std::min(minimumElevation, elevation);
        maximumElevation = std::max(maximumElevation, elevation);
        elevationAreaSum += elevation * area;
        mohoDepthAreaSum += cell.mohoDepthMeters * area;
        maximumMohoDepth = std::max(maximumMohoDepth, cell.mohoDepthMeters);
        maximumDisequilibrium = std::max(maximumDisequilibrium, std::abs(elevation - cell.equilibriumElevationMeters));

        const std::size_t binIndex = resolveHypsometricBinIndex(elevation);
        totalBinAreas[binIndex] += area;
        if (hasCrustCells && crustEvolution::isContinentalCrustCell(crustState.cells[cellIndex])) {
            continentalElevationAreaSum += elevation * area;
            continentalAreaSum += area;
            continentalBinAreas[binIndex] += area;
        } else {
            oceanicElevationAreaSum += elevation * area;
            oceanicAreaSum += area;
            oceanicBinAreas[binIndex] += area;
        }
    }

    state.minimumElevationMeters = minimumElevation;
    state.maximumElevationMeters = maximumElevation;
    state.meanElevationMeters = elevationAreaSum * inverseTotalArea;
    state.meanOceanicElevationMeters = oceanicAreaSum > 0.0 ? (oceanicElevationAreaSum / oceanicAreaSum) : 0.0;
    state.meanContinentalElevationMeters =
        continentalAreaSum > 0.0 ? (continentalElevationAreaSum / continentalAreaSum) : 0.0;
    state.meanMohoDepthMeters = mohoDepthAreaSum * inverseTotalArea;
    state.maximumMohoDepthMeters = maximumMohoDepth;
    state.oceanicModalElevationMeters =
        computeModalElevationFromHistogram(oceanicBinAreas, state.meanOceanicElevationMeters);
    state.continentalModalElevationMeters =
        continentalAreaSum > 0.0
            ? computeModalElevationFromHistogram(continentalBinAreas, state.meanContinentalElevationMeters)
            : 0.0;
    state.hypsometricBimodalitySeparationMeters =
        (continentalAreaSum > 0.0 && oceanicAreaSum > 0.0)
            ? (state.continentalModalElevationMeters - state.oceanicModalElevationMeters)
            : 0.0;
    state.maximumIsostaticDisequilibriumMeters = maximumDisequilibrium;
    for (std::size_t binIndex = 0U; binIndex < hypsometricHistogramBinCount; ++binIndex) {
        state.hypsometricAreaFractions[binIndex] = totalBinAreas[binIndex] * inverseTotalArea;
    }
}

} // namespace derivean::simulation::planetaryIsostasy
