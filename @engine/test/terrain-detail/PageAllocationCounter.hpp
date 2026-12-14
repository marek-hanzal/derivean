#pragma once
#include <memory_resource>

namespace derivean::engine::test::terrainChecks {
// Observe the vector's allocator requests directly. Driver buffers and the process
// allocator's private rounding are outside this CPU measurement.
class PageAllocationCounter final : public std::pmr::memory_resource {
  public:
    [[nodiscard]] std::size_t allocationCount() const {
        return allocations;
    }

    [[nodiscard]] bool balanced(std::size_t pages, std::size_t capacityBytes) const {
        return pages == allocations && allocations == releases && capacityBytes == allocatedBytes &&
               allocatedBytes == releasedBytes;
    }

  private:
    void* do_allocate(std::size_t bytes, std::size_t alignment) override {
        auto* storage = std::pmr::new_delete_resource()->allocate(bytes, alignment);
        ++allocations;
        allocatedBytes += bytes;
        return storage;
    }

    void do_deallocate(void* storage, std::size_t bytes, std::size_t alignment) override {
        std::pmr::new_delete_resource()->deallocate(storage, bytes, alignment);
        ++releases;
        releasedBytes += bytes;
    }

    [[nodiscard]] bool do_is_equal(const std::pmr::memory_resource& other) const noexcept override {
        return this == &other;
    }

    std::size_t allocations = 0;
    std::size_t releases = 0;
    std::size_t allocatedBytes = 0;
    std::size_t releasedBytes = 0;
};
} // namespace derivean::engine::test::terrainChecks
