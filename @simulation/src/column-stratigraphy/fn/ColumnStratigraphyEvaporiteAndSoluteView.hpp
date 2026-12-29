#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

// Non-owning unit-stride view over cached per-column evaporite and dissolved pore solute areal totals [kg/m^2].
struct ColumnStratigraphyEvaporiteAndSoluteTotalsView {
    const double* evaporitePerArea = nullptr;
    const double* dissolvedCarbonateSolutePerArea = nullptr;
    const double* dissolvedSilicaSolutePerArea = nullptr;
    const double* dissolvedHaliteSolutePerArea = nullptr;
    bool hasCachedTotals = false;
};

[[nodiscard]] inline ColumnStratigraphyEvaporiteAndSoluteTotalsView buildColumnStratigraphyEvaporiteAndSoluteTotalsView(
    const ColumnStratigraphyState& state, std::size_t columnCount) noexcept {
    const auto& totals = state.evaporiteAndSoluteTotals;
    const bool ready = totals.evaporiteMassPerAreaKilogramsPerSquareMeter.size() == columnCount &&
                       totals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter.size() == columnCount &&
                       totals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter.size() == columnCount &&
                       totals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter.size() == columnCount;
    if (!ready) {
        return {};
    }
    return ColumnStratigraphyEvaporiteAndSoluteTotalsView{
        .evaporitePerArea = totals.evaporiteMassPerAreaKilogramsPerSquareMeter.data(),
        .dissolvedCarbonateSolutePerArea = totals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter.data(),
        .dissolvedSilicaSolutePerArea = totals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter.data(),
        .dissolvedHaliteSolutePerArea = totals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter.data(),
        .hasCachedTotals = true,
    };
}

inline void readColumnEvaporiteAndSolutePerArea(const ColumnStratigraphyState& state,
                                                const ColumnStratigraphyEvaporiteAndSoluteTotalsView& view,
                                                std::size_t columnIndex, double& evaporitePerAreaOut,
                                                double& carbonateSolutePerAreaOut, double& silicaSolutePerAreaOut,
                                                double& haliteSolutePerAreaOut) noexcept {
    if (view.hasCachedTotals) {
        evaporitePerAreaOut = view.evaporitePerArea[columnIndex];
        carbonateSolutePerAreaOut = view.dissolvedCarbonateSolutePerArea[columnIndex];
        silicaSolutePerAreaOut = view.dissolvedSilicaSolutePerArea[columnIndex];
        haliteSolutePerAreaOut = view.dissolvedHaliteSolutePerArea[columnIndex];
        return;
    }
    evaporitePerAreaOut = 0.0;
    carbonateSolutePerAreaOut = 0.0;
    silicaSolutePerAreaOut = 0.0;
    haliteSolutePerAreaOut = 0.0;
    const std::uint32_t activeCount = std::min(static_cast<std::uint32_t>(state.activeUnitCount[columnIndex]),
                                               static_cast<std::uint32_t>(state.layers.size()));
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        const auto& layer = state.layers[unitIndex];
        evaporitePerAreaOut += layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex];
        carbonateSolutePerAreaOut += layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
        silicaSolutePerAreaOut += layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
        haliteSolutePerAreaOut += layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
    }
}

} // namespace derivean::simulation::columnStratigraphy
