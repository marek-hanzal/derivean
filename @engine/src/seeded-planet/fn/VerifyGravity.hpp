#pragma once
#include "gravity/fn/Gravity.hpp"
#include <bit>
#include <cstdint>
#include <format>

namespace derivean::engine::seededPlanet {
// S05 uses only the ordered tetrahedra and their total masses (docs/seeded-graph.md).
// Verify every binary64 input, including signed zeros. An equal revision or equal density is insufficient.
[[nodiscard]] inline std::expected<void, std::string> verifyGravitySources(
    const simulation::gravity::GravityField& source, const simulation::gravity::GravityField& candidate) {
    const auto count = source.massesKilograms.size();
    if (count == 0 || count != candidate.massesKilograms.size() || count != source.fields->extents.size() ||
        count != candidate.fields->extents.size()) {
        return std::unexpected(std::format("Inconsistent S05 inputs. {} masses and {} volumes before exchange, "
                                           "{} masses and {} volumes after",
                                           count, source.fields->extents.size(), candidate.massesKilograms.size(),
                                           candidate.fields->extents.size()));
    }
    const auto identical = [](double first, double second) {
        return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
    };
    for (std::size_t point = 0; point < count; ++point) {
        if (!identical(source.massesKilograms[point], candidate.massesKilograms[point])) {
            return std::unexpected(std::format("S05 mass changed at point {} from {} kg to {} kg", point,
                                               source.massesKilograms[point], candidate.massesKilograms[point]));
        }
        const auto& before = source.fields->extents[point].cornersMeters;
        const auto& after = candidate.fields->extents[point].cornersMeters;
        for (std::size_t corner = 0; corner < before.size(); ++corner) {
            const auto& first = before[corner];
            const auto& second = after[corner];
            if (!identical(first.coordinateX, second.coordinateX) ||
                !identical(first.coordinateY, second.coordinateY) ||
                !identical(first.coordinateZ, second.coordinateZ)) {
                return std::unexpected(
                    std::format("S05 point {} corner {} changed from ({}, {}, {}) m to ({}, {}, {}) m", point, corner,
                                first.coordinateX, first.coordinateY, first.coordinateZ, second.coordinateX,
                                second.coordinateY, second.coordinateZ));
            }
        }
    }
    return {};
}
} // namespace derivean::engine::seededPlanet
