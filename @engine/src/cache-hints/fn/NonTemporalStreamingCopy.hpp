#pragma once

// Portable non-temporal streaming byte copy & 64-byte aligned streaming store for large write-only staging buffers
// (>= 256 KiB) that are not immediately re-read by the CPU, preserving hot L1/L2 working sets from cache eviction.
// - ARM64 (Apple Silicon): 128-bit pair non-temporal loads/stores (LDNP / STNP) aligned to 64/128B cache lines +
//   inner-shareable store barrier (DMB ISHST).
// - x86-64 (AVX2 / AVX-512 / SSE2): Google Highway hwy::Stream (VMOVNTDQ / MOVNTDQ) + hwy::FlushStream (SFENCE).
// - Sanitizers (ASan/TSan): falls back cleanly to standard std::memcpy so every byte access remains instrumented.
// See docs/credits.md: Google Highway, ARM Architecture Reference Manual (DDI 0487), Intel Optimization Manual, and
// AMD Software Optimization Guide.

#include <hwy/cache_control.h>
#include <hwy/highway.h>

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstring>

#if defined(__aarch64__) && (defined(__clang__) || defined(__GNUC__))
#include <arm_neon.h>
#endif

#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
#define DERIVEAN_NON_TEMPORAL_SANITIZER_ACTIVE 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || __has_feature(memory_sanitizer)
#define DERIVEAN_NON_TEMPORAL_SANITIZER_ACTIVE 1
#else
#define DERIVEAN_NON_TEMPORAL_SANITIZER_ACTIVE 0
#endif
#else
#define DERIVEAN_NON_TEMPORAL_SANITIZER_ACTIVE 0
#endif

namespace derivean::engine::cacheHints {

inline constexpr std::size_t nonTemporalStoreAlignmentBytes = 64U;
inline constexpr std::size_t nonTemporalCacheLineBlockBytes = 128U;
// Default minimum transfer size above L1D (128 KiB on Apple Silicon) where write-only streaming protects hot L1/L2.
inline constexpr std::size_t nonTemporalStreamingThresholdBytes = 256U * 1024U;

// Orders all prior non-temporal streaming stores globally visible before subsequent stores or thread publication.
// Emits SFENCE on x86-64 (via Google Highway hwy::FlushStream) and DMB ISHST on ARM64.
inline void flushNonTemporalStores() noexcept {
#if !DERIVEAN_NON_TEMPORAL_SANITIZER_ACTIVE && defined(__aarch64__) && (defined(__clang__) || defined(__GNUC__))
    __asm__ volatile("dmb ishst" ::: "memory");
#elif defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
    hwy::FlushStream();
#else
    std::atomic_thread_fence(std::memory_order_release);
#endif
}

namespace detail {

// Portable Google Highway streaming store of exactly 64 bytes into a 64-byte-aligned destination address
// (lowers to AVX-512/AVX2 VMOVNTDQ or SSE2 MOVNTDQ on x86-64).
inline void storeNonTemporal64ByteAlignedHighway(std::uint8_t* destinationBytes,
                                                 const std::uint8_t* sourceBytes) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<std::uint8_t> byteTag;
    const std::size_t laneCount = highway::Lanes(byteTag);
    for (std::size_t offset = 0U; offset < nonTemporalStoreAlignmentBytes; offset += laneCount) {
        const auto vectorBlock = highway::LoadU(byteTag, sourceBytes + offset);
        highway::Stream(vectorBlock, byteTag, destinationBytes + offset);
    }
}

#if !DERIVEAN_NON_TEMPORAL_SANITIZER_ACTIVE && defined(__aarch64__) && (defined(__clang__) || defined(__GNUC__))
inline void streamNonTemporal128ByteAlignedArm64(void* destinationByteAddress, const std::uint8_t* sourceBytes,
                                                 bool sourceIsSixteenByteAligned) noexcept {
    auto* destinationBytes = static_cast<std::uint8_t*>(destinationByteAddress);
    uint8x16_t registerZero;
    uint8x16_t registerOne;
    uint8x16_t registerTwo;
    uint8x16_t registerThree;
    uint8x16_t registerFour;
    uint8x16_t registerFive;
    uint8x16_t registerSix;
    uint8x16_t registerSeven;
    if (sourceIsSixteenByteAligned) {
        __asm__ volatile(
            "ldnp %q[vectorZero], %q[vectorOne], [%[sourcePointer]]\n\t"
            "ldnp %q[vectorTwo], %q[vectorThree], [%[sourcePointer], #32]\n\t"
            "ldnp %q[vectorFour], %q[vectorFive], [%[sourcePointer], #64]\n\t"
            "ldnp %q[vectorSix], %q[vectorSeven], [%[sourcePointer], #96]\n\t"
            "stnp %q[vectorZero], %q[vectorOne], [%[destinationPointer]]\n\t"
            "stnp %q[vectorTwo], %q[vectorThree], [%[destinationPointer], #32]\n\t"
            "stnp %q[vectorFour], %q[vectorFive], [%[destinationPointer], #64]\n\t"
            "stnp %q[vectorSix], %q[vectorSeven], [%[destinationPointer], #96]\n\t"
            : [vectorZero] "=w"(registerZero), [vectorOne] "=w"(registerOne), [vectorTwo] "=w"(registerTwo),
              [vectorThree] "=w"(registerThree), [vectorFour] "=w"(registerFour), [vectorFive] "=w"(registerFive),
              [vectorSix] "=w"(registerSix), [vectorSeven] "=w"(registerSeven), "=m"(*destinationBytes)
            : [sourcePointer] "r"(sourceBytes), [destinationPointer] "r"(destinationBytes)
            : "memory");
    } else {
        registerZero = vld1q_u8(sourceBytes);
        registerOne = vld1q_u8(sourceBytes + 16U);
        registerTwo = vld1q_u8(sourceBytes + 32U);
        registerThree = vld1q_u8(sourceBytes + 48U);
        registerFour = vld1q_u8(sourceBytes + 64U);
        registerFive = vld1q_u8(sourceBytes + 80U);
        registerSix = vld1q_u8(sourceBytes + 96U);
        registerSeven = vld1q_u8(sourceBytes + 112U);
        __asm__ volatile(
            "stnp %q[vectorZero], %q[vectorOne], [%[destinationPointer]]\n\t"
            "stnp %q[vectorTwo], %q[vectorThree], [%[destinationPointer], #32]\n\t"
            "stnp %q[vectorFour], %q[vectorFive], [%[destinationPointer], #64]\n\t"
            "stnp %q[vectorSix], %q[vectorSeven], [%[destinationPointer], #96]\n\t"
            : "=m"(*destinationBytes)
            : [vectorZero] "w"(registerZero), [vectorOne] "w"(registerOne), [vectorTwo] "w"(registerTwo),
              [vectorThree] "w"(registerThree), [vectorFour] "w"(registerFour), [vectorFive] "w"(registerFive),
              [vectorSix] "w"(registerSix), [vectorSeven] "w"(registerSeven), [destinationPointer] "r"(destinationBytes)
            : "memory");
    }
}

inline void storeNonTemporal64ByteAlignedArm64(void* destinationByteAddress, const std::uint8_t* sourceBytes) noexcept {
    auto* destinationBytes = static_cast<std::uint8_t*>(destinationByteAddress);
    uint8x16_t registerZero;
    uint8x16_t registerOne;
    uint8x16_t registerTwo;
    uint8x16_t registerThree;
    if ((reinterpret_cast<std::uintptr_t>(sourceBytes) & 15U) == 0U) {
        __asm__ volatile("ldnp %q[vectorZero], %q[vectorOne], [%[sourcePointer]]\n\t"
                         "ldnp %q[vectorTwo], %q[vectorThree], [%[sourcePointer], #32]\n\t"
                         "stnp %q[vectorZero], %q[vectorOne], [%[destinationPointer]]\n\t"
                         "stnp %q[vectorTwo], %q[vectorThree], [%[destinationPointer], #32]\n\t"
                         : [vectorZero] "=w"(registerZero), [vectorOne] "=w"(registerOne),
                           [vectorTwo] "=w"(registerTwo), [vectorThree] "=w"(registerThree), "=m"(*destinationBytes)
                         : [sourcePointer] "r"(sourceBytes), [destinationPointer] "r"(destinationBytes)
                         : "memory");
    } else {
        registerZero = vld1q_u8(sourceBytes);
        registerOne = vld1q_u8(sourceBytes + 16U);
        registerTwo = vld1q_u8(sourceBytes + 32U);
        registerThree = vld1q_u8(sourceBytes + 48U);
        __asm__ volatile("stnp %q[vectorZero], %q[vectorOne], [%[destinationPointer]]\n\t"
                         "stnp %q[vectorTwo], %q[vectorThree], [%[destinationPointer], #32]\n\t"
                         : "=m"(*destinationBytes)
                         : [vectorZero] "w"(registerZero), [vectorOne] "w"(registerOne), [vectorTwo] "w"(registerTwo),
                           [vectorThree] "w"(registerThree), [destinationPointer] "r"(destinationBytes)
                         : "memory");
    }
}
#endif

} // namespace detail

// Writes exactly 64 bytes from sourceByteAddress into a 64-byte-aligned destinationByteAddress without allocating
// cache lines on write. Callers must call flushNonTemporalStores() after completing a batch of streaming writes.
inline void storeNonTemporal64ByteAligned(void* destinationByteAddress, const void* sourceByteAddress) noexcept {
    auto* destinationBytes = static_cast<std::uint8_t*>(destinationByteAddress);
    const auto* sourceBytes = static_cast<const std::uint8_t*>(sourceByteAddress);
#if DERIVEAN_NON_TEMPORAL_SANITIZER_ACTIVE
    std::memcpy(destinationBytes, sourceBytes, nonTemporalStoreAlignmentBytes);
#elif defined(__aarch64__) && (defined(__clang__) || defined(__GNUC__))
    detail::storeNonTemporal64ByteAlignedArm64(destinationBytes, sourceBytes);
#else
    detail::storeNonTemporal64ByteAlignedHighway(destinationBytes, sourceBytes);
#endif
}

// Copies byteCount bytes from sourceByteAddress to destinationByteAddress, switching to non-temporal streaming stores
// once byteCount >= nonTemporalThresholdBytes (with aligned 64B/128B main body, scalar head/tail, overlap fallback,
// and a trailing store fence). Intended strictly for large write-only staging buffers not immediately re-read by CPU.
inline void copyNonTemporalBytes(void* destinationByteAddress, const void* sourceByteAddress, std::size_t byteCount,
                                 std::size_t nonTemporalThresholdBytes = nonTemporalStreamingThresholdBytes) noexcept {
    if (byteCount == 0U || destinationByteAddress == nullptr || sourceByteAddress == nullptr ||
        destinationByteAddress == sourceByteAddress) {
        return;
    }
    const auto destinationInteger = reinterpret_cast<std::uintptr_t>(destinationByteAddress);
    const auto sourceInteger = reinterpret_cast<std::uintptr_t>(sourceByteAddress);
    const std::uintptr_t addressDistance = destinationInteger > sourceInteger ? (destinationInteger - sourceInteger)
                                                                              : (sourceInteger - destinationInteger);
    if (addressDistance < byteCount) {
        std::memmove(destinationByteAddress, sourceByteAddress, byteCount);
        return;
    }

#if DERIVEAN_NON_TEMPORAL_SANITIZER_ACTIVE
    static_cast<void>(nonTemporalThresholdBytes);
    std::memcpy(destinationByteAddress, sourceByteAddress, byteCount);
#else
    if (byteCount < nonTemporalThresholdBytes || byteCount < nonTemporalStoreAlignmentBytes) {
        std::memcpy(destinationByteAddress, sourceByteAddress, byteCount);
        return;
    }

    auto* destinationBytes = static_cast<std::uint8_t*>(destinationByteAddress);
    const auto* sourceBytes = static_cast<const std::uint8_t*>(sourceByteAddress);
    std::size_t remainingBytes = byteCount;

    const std::size_t misalignmentBytes = destinationInteger & (nonTemporalStoreAlignmentBytes - 1U);
    if (misalignmentBytes != 0U) {
        const std::size_t headByteCount = nonTemporalStoreAlignmentBytes - misalignmentBytes;
        if (headByteCount >= remainingBytes) {
            std::memcpy(destinationBytes, sourceBytes, remainingBytes);
            return;
        }
        std::memcpy(destinationBytes, sourceBytes, headByteCount);
        destinationBytes += headByteCount;
        sourceBytes += headByteCount;
        remainingBytes -= headByteCount;
    }

#if defined(__aarch64__) && (defined(__clang__) || defined(__GNUC__))
    if (remainingBytes >= nonTemporalStoreAlignmentBytes &&
        (reinterpret_cast<std::uintptr_t>(destinationBytes) & (nonTemporalCacheLineBlockBytes - 1U)) != 0U) {
        detail::storeNonTemporal64ByteAlignedArm64(destinationBytes, sourceBytes);
        destinationBytes += nonTemporalStoreAlignmentBytes;
        sourceBytes += nonTemporalStoreAlignmentBytes;
        remainingBytes -= nonTemporalStoreAlignmentBytes;
    }
    const bool sourceIsSixteenByteAligned = (reinterpret_cast<std::uintptr_t>(sourceBytes) & 15U) == 0U;
    while (remainingBytes >= nonTemporalCacheLineBlockBytes) {
        detail::streamNonTemporal128ByteAlignedArm64(destinationBytes, sourceBytes, sourceIsSixteenByteAligned);
        destinationBytes += nonTemporalCacheLineBlockBytes;
        sourceBytes += nonTemporalCacheLineBlockBytes;
        remainingBytes -= nonTemporalCacheLineBlockBytes;
    }
    if (remainingBytes >= nonTemporalStoreAlignmentBytes) {
        detail::storeNonTemporal64ByteAlignedArm64(destinationBytes, sourceBytes);
        destinationBytes += nonTemporalStoreAlignmentBytes;
        sourceBytes += nonTemporalStoreAlignmentBytes;
        remainingBytes -= nonTemporalStoreAlignmentBytes;
    }
#else
    while (remainingBytes >= nonTemporalStoreAlignmentBytes) {
        detail::storeNonTemporal64ByteAlignedHighway(destinationBytes, sourceBytes);
        destinationBytes += nonTemporalStoreAlignmentBytes;
        sourceBytes += nonTemporalStoreAlignmentBytes;
        remainingBytes -= nonTemporalStoreAlignmentBytes;
    }
#endif

    if (remainingBytes > 0U) {
        std::memcpy(destinationBytes, sourceBytes, remainingBytes);
    }
    flushNonTemporalStores();
#endif
}

} // namespace derivean::engine::cacheHints

#undef DERIVEAN_NON_TEMPORAL_SANITIZER_ACTIVE
