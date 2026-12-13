#pragma once
#include <algorithm>
#include <cstdint>
#include <exception>
#include <thread>
#include <vector>

namespace derivean::simulation {
template <class Operation>
bool parallelRanges(std::uint32_t count, std::uint32_t minimumRange, const Operation& operation) {
    const auto workers =
        std::min(std::max(2u, std::thread::hardware_concurrency()) - 1u, std::max(1u, count / minimumRange));
    std::vector<std::exception_ptr> errors(workers);
    std::vector<int> valid(workers);
    const auto run = [&](unsigned worker) {
        try {
            valid[worker] = operation(count * worker / workers, count * (worker + 1) / workers);
        } catch (...) {
            errors[worker] = std::current_exception();
        }
    };
    {
        std::vector<std::jthread> tasks;
        for (unsigned worker = 1; worker < workers; ++worker) {
            tasks.emplace_back(run, worker);
        }
        run(0);
    }
    for (unsigned worker = 0; worker < workers; ++worker) {
        if (errors[worker]) {
            std::rethrow_exception(errors[worker]);
        }
        if (!valid[worker]) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::simulation
