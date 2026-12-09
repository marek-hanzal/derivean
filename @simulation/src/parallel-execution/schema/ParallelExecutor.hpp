#pragma once

#include <cstddef>

namespace derivean::simulation {

struct ParallelExecutor {
    using Task = void (*)(void*, std::size_t, std::size_t) noexcept;
    void* context = nullptr;
    std::size_t slotCount = 1U;
    void (*dispatch)(void*, std::size_t, Task, void*) = nullptr;
};

} // namespace derivean::simulation
