#pragma once
#include "calculation-acceptance/CompletionOrder.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "seeded-planet/schema/Initialization.hpp"
#include <array>
#include <functional>
#include <type_traits>

namespace derivean::engine::test::seededStudy {
// S04 passes its point callback directly, and the convergence graph schedules one node at a time.
struct ObservedQueue {
    OrderedBatches scheduling;
    const seededPlanet::Store& store;
    seededPlanet::Store::View visible;
    std::array<std::size_t, 2> materialSizes{};
    std::size_t materialBatches{};

    void runBatch(std::size_t count, auto&& evaluate) {
        if (count > 1) {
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
        require(materialSizes == std::array{count, count},
                std::format("S08 material batches {} and {}, expected two of {} points", materialSizes[0],
                            materialSizes[1], count));
    }
};
} // namespace derivean::engine::test::seededStudy
