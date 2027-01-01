#include "resource/fn/DecodeSixteenBitDeltaFilter.hpp"

#include <cstddef>
#include <cstdio>
#include <cstring>
#include <memory>

namespace derivean::terrain {

bool decodeSecondOrderSixteenBitDeltaByteSplit(std::span<const std::uint8_t> encodedBytes,
                                               std::span<std::uint8_t> decodedBytes) noexcept {
    if (encodedBytes.size() != decodedBytes.size() || (encodedBytes.size() % 2U) != 0U) {
        return false;
    }
    const std::size_t elementCount = encodedBytes.size() / 2U;
    const std::uint8_t* const lowBytePlane = encodedBytes.data();
    const std::uint8_t* const highBytePlane = encodedBytes.data() + elementCount;
    std::uint8_t* const destinationBytes = decodedBytes.data();

    std::uint16_t previousFirst = 0U;
    std::uint16_t previousSecond = 0U;
    for (std::size_t elementIndex = 0U; elementIndex < elementCount; ++elementIndex) {
        const std::uint32_t zigzagValue = static_cast<std::uint32_t>(lowBytePlane[elementIndex]) |
                                          (static_cast<std::uint32_t>(highBytePlane[elementIndex]) << 8U);
        const auto residualUnsigned = static_cast<std::uint16_t>((zigzagValue >> 1U) ^ (0U - (zigzagValue & 1U)));
        const auto predictedValue =
            static_cast<std::uint16_t>(static_cast<std::uint16_t>(2U * previousFirst) - previousSecond);
        const auto restoredValue = static_cast<std::uint16_t>(predictedValue + residualUnsigned);

        const std::size_t outputOffset = elementIndex * 2U;
        destinationBytes[outputOffset] = static_cast<std::uint8_t>(restoredValue & 0xFFU);
        destinationBytes[outputOffset + 1U] = static_cast<std::uint8_t>(restoredValue >> 8U);

        previousSecond = previousFirst;
        previousFirst = restoredValue;
    }
    return true;
}

bool applyInverseEmbeddedResourceFilters(const EmbeddedResourceBundleDescriptor& descriptor,
                                         std::uint8_t* alignedBasePointer) noexcept {
    std::unique_ptr<std::uint8_t[]> filterScratchBuffer;
    std::size_t filterScratchCapacityBytes = 0U;

    for (const EmbeddedResourceManifestEntry& entry : descriptor.manifestEntries) {
        if (entry.filterKind == EmbeddedResourceFilterKind::None || entry.uncompressedSizeBytes == 0U) {
            continue;
        }
        if (entry.filterKind != EmbeddedResourceFilterKind::SecondOrderSixteenBitDeltaByteSplit) {
            std::fprintf(stderr, "[terrain] Embedded resource bundle '%.*s': unsupported entry filter kind\n",
                         static_cast<int>(descriptor.bundleName.size()), descriptor.bundleName.data());
            return false;
        }
        if (filterScratchCapacityBytes < entry.uncompressedSizeBytes) {
            try {
                filterScratchBuffer = std::make_unique_for_overwrite<std::uint8_t[]>(entry.uncompressedSizeBytes);
                filterScratchCapacityBytes = entry.uncompressedSizeBytes;
            } catch (...) {
                std::fprintf(stderr, "[terrain] Embedded resource bundle '%.*s': failed to allocate inverse filter\n",
                             static_cast<int>(descriptor.bundleName.size()), descriptor.bundleName.data());
                return false;
            }
        }
        const std::span<const std::uint8_t> encodedSlice(alignedBasePointer + entry.uncompressedOffsetBytes,
                                                         entry.uncompressedSizeBytes);
        const std::span<std::uint8_t> decodedSlice(filterScratchBuffer.get(), entry.uncompressedSizeBytes);
        if (!decodeSecondOrderSixteenBitDeltaByteSplit(encodedSlice, decodedSlice)) {
            std::fprintf(stderr, "[terrain] Embedded resource bundle '%.*s': sixteen-bit filter decode failed\n",
                         static_cast<int>(descriptor.bundleName.size()), descriptor.bundleName.data());
            return false;
        }
        std::memcpy(alignedBasePointer + entry.uncompressedOffsetBytes, filterScratchBuffer.get(),
                    entry.uncompressedSizeBytes);
    }
    return true;
}

} // namespace derivean::terrain
