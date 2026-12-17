#pragma once

#include "history/constant/HistoryConstants.hpp"

#include <cstddef>

#if defined(__SANITIZE_ADDRESS__)
#define DERIVEAN_HISTORY_ADDRESS_SANITIZER_ACTIVE 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define DERIVEAN_HISTORY_ADDRESS_SANITIZER_ACTIVE 1
#endif
#endif

#if defined(DERIVEAN_HISTORY_ADDRESS_SANITIZER_ACTIVE)
#include <sanitizer/asan_interface.h>
#endif

namespace derivean::simulation::history {

[[nodiscard]] inline constexpr bool isAddressSanitizerActive() noexcept {
#if defined(DERIVEAN_HISTORY_ADDRESS_SANITIZER_ACTIVE)
    return true;
#else
    return false;
#endif
}

inline constexpr std::size_t addressSanitizerRedzoneBytes =
    isAddressSanitizerActive() ? historyCacheLineAlignmentBytes : 0U;

inline void poisonMemoryRegion(const void* address, std::size_t byteCount) noexcept {
#if defined(DERIVEAN_HISTORY_ADDRESS_SANITIZER_ACTIVE)
    if (address != nullptr && byteCount > 0U) {
        ASAN_POISON_MEMORY_REGION(address, byteCount);
    }
#else
    static_cast<void>(address);
    static_cast<void>(byteCount);
#endif
}

inline void unpoisonMemoryRegion(const void* address, std::size_t byteCount) noexcept {
#if defined(DERIVEAN_HISTORY_ADDRESS_SANITIZER_ACTIVE)
    if (address != nullptr && byteCount > 0U) {
        ASAN_UNPOISON_MEMORY_REGION(address, byteCount);
    }
#else
    static_cast<void>(address);
    static_cast<void>(byteCount);
#endif
}

[[nodiscard]] inline bool isMemoryAddressPoisoned(const void* address) noexcept {
#if defined(DERIVEAN_HISTORY_ADDRESS_SANITIZER_ACTIVE)
    return address != nullptr && __asan_address_is_poisoned(address) != 0;
#else
    static_cast<void>(address);
    return false;
#endif
}

[[nodiscard]] inline constexpr std::size_t alignUpBytes(std::size_t value, std::size_t alignmentBytes) noexcept {
    const std::size_t mask = alignmentBytes - 1U;
    return (value + mask) & ~mask;
}

} // namespace derivean::simulation::history
