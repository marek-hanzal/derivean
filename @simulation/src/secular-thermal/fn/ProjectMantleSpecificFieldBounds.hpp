#pragma once

#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::secularThermal {

// Exact mass-weighted conservative slack-proportional projection of specific field q_i = Q_i / m_i onto
// [minimumSpecific, maximumSpecific] while preserving sum_i A_i * Q_i to machine precision.
// When `componentCellIndices` is non-empty, operates strictly over that single connected component so neither
// quiescent cells nor disconnected remote active components ever exchange conserved inventory across zero-flux cuts.
inline void projectMantleSpecificFieldOntoBounds(const sphere::VoronoiSphereGrid& grid,
                                                 std::span<const double> columnMasses, double minimumSpecific,
                                                 double maximumSpecific, std::span<double> columnValuesInOut,
                                                 std::span<const std::uint32_t> componentCellIndices = {}) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const bool hasMasses = !columnMasses.empty();
    const bool useComponentSubset = !componentCellIndices.empty();
    const std::size_t entryCount = useComponentSubset ? componentCellIndices.size() : cellCount;
    const auto resolveCellIndex = [&](std::size_t entryIndex) noexcept -> std::size_t {
        return useComponentSubset ? static_cast<std::size_t>(componentCellIndices[entryIndex]) : entryIndex;
    };

    double residualTotal = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t cellIndex = resolveCellIndex(entryIndex);
        const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
        const double rawSpecific = columnValuesInOut[cellIndex] / cellMass;
        const double clampedSpecific = std::clamp(rawSpecific, minimumSpecific, maximumSpecific);
        if (clampedSpecific != rawSpecific) {
            const double clampedColumn = clampedSpecific * cellMass;
            residualTotal += (columnValuesInOut[cellIndex] - clampedColumn) * grid.cellAreasSquareMeters[cellIndex];
            columnValuesInOut[cellIndex] = clampedColumn;
        }
    }
    if (residualTotal == 0.0) {
        return;
    }

    const bool reduceSlack = residualTotal < 0.0;
    double totalSlack = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t cellIndex = resolveCellIndex(entryIndex);
        const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
        const double specific = columnValuesInOut[cellIndex] / cellMass;
        const double slack = reduceSlack ? (specific - minimumSpecific) : (maximumSpecific - specific);
        totalSlack += std::max(0.0, slack) * cellMass * grid.cellAreasSquareMeters[cellIndex];
    }
    if (totalSlack <= 0.0) {
        return;
    }
    const double scaleFraction = std::clamp(std::abs(residualTotal) / totalSlack, 0.0, 1.0);
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t cellIndex = resolveCellIndex(entryIndex);
        const double cellMass = hasMasses ? columnMasses[cellIndex] : 1.0;
        const double specific = columnValuesInOut[cellIndex] / cellMass;
        const double adjusted =
            reduceSlack ? std::max(minimumSpecific, specific - scaleFraction * (specific - minimumSpecific))
                        : std::min(maximumSpecific, specific + scaleFraction * (maximumSpecific - specific));
        columnValuesInOut[cellIndex] = adjusted * cellMass;
    }
}

} // namespace derivean::simulation::secularThermal
