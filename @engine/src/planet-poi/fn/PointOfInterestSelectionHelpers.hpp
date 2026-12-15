#pragma once

#include "crustal-tectonics/schema/FaultRegime.hpp"
#include "planet-poi/fn/ColumnSurfaceSummary.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <string>
#include <vector>

namespace derivean::engine::planetPointOfInterest {

struct ScoredColumnCandidate {
    std::uint32_t columnIndex = 0U;
    double score = 0.0;
};

[[nodiscard]] inline std::string formatGroupedInteger(double value) {
    const long long rounded = std::llround(value);
    const std::string digits = std::to_string(std::abs(rounded));
    std::string formatted;
    if (rounded < 0) {
        formatted.push_back('-');
    }
    for (std::size_t index = 0U; index < digits.size(); ++index) {
        if (index > 0U && ((digits.size() - index) % 3U == 0U)) {
            formatted.push_back(' ');
        }
        formatted.push_back(digits[index]);
    }
    return formatted;
}

[[nodiscard]] inline std::string formatSignedElevation(double meters) {
    const char* sign = meters >= 0.0 ? "+" : "-";
    const double magnitude = std::abs(meters);
    if (magnitude >= 1000.0) {
        return std::format("{}{:.1f} km", sign, magnitude * 1.0e-3);
    }
    return std::format("{}{:.0f} m", sign, magnitude);
}

[[nodiscard]] inline std::string formatHeatFluxSummary(double wattsPerSquareMeter) {
    if (wattsPerSquareMeter >= 1.0) {
        return std::format("{:.2f} W/m² heat flux", wattsPerSquareMeter);
    }
    return std::format("{:.1f} mW/m² heat flux", wattsPerSquareMeter * 1.0e3);
}

[[nodiscard]] inline const char* faultRegimeLabel(simulation::crustalTectonics::FaultRegime regime) noexcept {
    switch (regime) {
    case simulation::crustalTectonics::FaultRegime::thrust:
        return "Thrust";
    case simulation::crustalTectonics::FaultRegime::normal:
        return "Normal";
    case simulation::crustalTectonics::FaultRegime::strikeSlip:
        return "Strike-Slip";
    case simulation::crustalTectonics::FaultRegime::none:
        return "None";
    }
    return "Fault";
}

[[nodiscard]] inline bool isLocalColumnExtremum(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                const std::vector<ColumnSurfaceSample>& samples, std::uint32_t column,
                                                double ColumnSurfaceSample::* field, bool findMaximum) noexcept {
    const double centerValue = samples[column].*field;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[column];
    for (std::uint8_t index = 0U; index < neighborCount; ++index) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[column][index];
        if (neighbor >= samples.size()) {
            continue;
        }
        const double neighborValue = samples[neighbor].*field;
        if (findMaximum ? (neighborValue > centerValue) : (neighborValue < centerValue)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline std::vector<std::uint32_t> selectSeparatedColumns(
    std::vector<ScoredColumnCandidate> candidates, const std::vector<ColumnSurfaceSample>& samples,
    std::size_t maximumCount, double minimumSeparationCosine, const std::vector<std::uint32_t>& existingColumns = {}) {
    std::ranges::sort(candidates, [](const ScoredColumnCandidate& left, const ScoredColumnCandidate& right) {
        if (left.score != right.score) {
            return left.score > right.score;
        }
        return left.columnIndex < right.columnIndex;
    });
    std::vector<std::uint32_t> chosen = existingColumns;
    std::vector<std::uint32_t> selected;
    for (const ScoredColumnCandidate& candidate : candidates) {
        if (selected.size() >= maximumCount) {
            break;
        }
        const auto& direction = samples[candidate.columnIndex].unitDirection;
        const bool tooClose = std::ranges::any_of(chosen, [&](std::uint32_t pickedColumn) {
            return pickedColumn == candidate.columnIndex ||
                   core::computeDotProduct(samples[pickedColumn].unitDirection, direction) > minimumSeparationCosine;
        });
        if (!tooClose) {
            chosen.push_back(candidate.columnIndex);
            selected.push_back(candidate.columnIndex);
        }
    }
    return selected;
}

} // namespace derivean::engine::planetPointOfInterest
