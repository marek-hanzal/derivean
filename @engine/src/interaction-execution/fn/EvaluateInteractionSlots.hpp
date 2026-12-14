#pragma once

#include <cstddef>
#include <expected>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::interaction {
// The queue completes one whole batch before the caller can see any slot. Workers only read the frozen
// requests and write their own slots. The first failing request in input order determines the error.
template <class Queue, class Request, class Evaluate>
[[nodiscard]] auto evaluateInteractionSlots(Queue& queue, std::span<const Request> requests,
                                            const Evaluate& evaluate)
    -> std::expected<std::vector<typename std::invoke_result_t<const Evaluate&, const Request&>::value_type>,
                     std::string> {
    using Slot = std::invoke_result_t<const Evaluate&, const Request&>;
    using Reading = typename Slot::value_type;
    std::vector<std::optional<Slot>> slots(requests.size());
    if (!requests.empty()) {
        queue.runBatch(requests.size(), [&](std::size_t index) {
            slots[index].emplace(std::invoke(evaluate, requests[index]));
        });
    }

    std::vector<Reading> readings;
    readings.reserve(slots.size());
    for (auto& slot : slots) {
        if (!slot) {
            return std::unexpected("unfilled interaction slot");
        }
        if (!*slot) {
            return std::unexpected(std::move(slot->error()));
        }
        readings.push_back(std::move(**slot));
    }
    return readings;
}
} // namespace derivean::engine::interaction
