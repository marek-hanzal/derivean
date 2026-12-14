#pragma once
#include "calculation-acceptance/CompletionOrder.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "seeded-planet/schema/Initialization.hpp"
#include <array>
#include <functional>
#include <type_traits>

namespace derivean::engine::test::seededStudy {
// GravityBatch passes an erased pair evaluator. S04 passes its point callback directly,
// and the convergence graph schedules one node at a time. Pair and point counts can coincide.
struct ObservedQueue {
    OrderedBatches scheduling;
    const seededPlanet::Store& store;
    seededPlanet::Store::View visible;
    std::array<std::size_t, 2> materialSizes{};
    std::array<std::size_t, 3> pairCounts{};
    std::size_t materialBatches{};
    std::size_t largestPairBatch{};

    void runBatch(std::size_t count, auto&& evaluate) {
        using Callback = std::remove_cvref_t<decltype(evaluate)>;
        if constexpr (std::is_same_v<Callback, std::function<void(std::size_t)>>) {
            pairCounts.at(materialBatches) += count;
            largestPairBatch = std::max(largestPairBatch, count);
        } else if (count > 1) {
            require(materialBatches < materialSizes.size(), "S08 unexpected extra material batch");
            materialSizes[materialBatches++] = count;
        }
        const auto inspect = [&] {
            require(store.read() == visible, "S08 exposed a partial planet during initialization");
        };
        inspect();
        scheduling.runBatch(count, [&](std::size_t index) {
            if (index == 0 || index + 1 == count) {
                inspect();
            }
            evaluate(index);
            if (index == count / 2) {
                inspect();
            }
        });
        inspect();
    }

    void check(std::size_t count) const {
        const auto pairs = count * (count - 1) / 2;
        require(materialSizes == std::array{count, count},
                std::format("S08 material batches {} and {}, expected two of {} points", materialSizes[0],
                            materialSizes[1], count));
        // Recover the source after relaxation, verify it with one new integration, then rebind after exchange.
        require(pairs > 0 && pairCounts[0] >= pairs && pairCounts[0] % pairs == 0 && pairCounts[1] == pairs &&
                    pairCounts[2] == 0 && largestPairBatch <= 4096,
                std::format("S08 gravity pairs before/between/after S04 batches {}/{}/{}, expected complete "
                            "passes of {} pairs then one pass then none, largest batch {}",
                            pairCounts[0], pairCounts[1], pairCounts[2], pairs, largestPairBatch));
    }
};
} // namespace derivean::engine::test::seededStudy
