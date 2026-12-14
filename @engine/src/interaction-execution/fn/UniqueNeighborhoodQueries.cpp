#include "interaction-execution/fn/ReadInteractionNeighborhoods.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>

namespace derivean::engine::interaction::detail {
namespace {
auto queryKey(const simulation::InteractionNeighborhoodQuery& query) {
    const auto& [owner, center, radius, support] = query;
    const auto& [lower, upper] = support;
    // Use exact input bits. Sort invalid coordinates without floating-point comparisons and let the reader reject them.
    const auto bits = [](double number) {
        return std::bit_cast<std::uint64_t>(number);
    };
    return std::array{std::uint64_t{owner},
                      bits(center.coordinateX),
                      bits(center.coordinateY),
                      bits(center.coordinateZ),
                      bits(radius),
                      bits(lower.coordinateX),
                      bits(lower.coordinateY),
                      bits(lower.coordinateZ),
                      bits(upper.coordinateX),
                      bits(upper.coordinateY),
                      bits(upper.coordinateZ)};
}
} // namespace

std::vector<simulation::InteractionNeighborhoodQuery> uniqueNeighborhoodQueries(
    std::span<const simulation::InteractionNeighborhoodQuery> queries) {
    std::vector<simulation::InteractionNeighborhoodQuery> ordered(queries.begin(), queries.end());
    std::ranges::sort(ordered, {}, queryKey);
    const auto duplicates = std::ranges::unique(ordered, {}, queryKey);
    ordered.erase(duplicates.begin(), duplicates.end());
    return ordered;
}
} // namespace derivean::engine::interaction::detail
