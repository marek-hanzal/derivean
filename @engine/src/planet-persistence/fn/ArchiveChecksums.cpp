#include "planet-persistence/fn/ArchiveChecksums.hpp"

#include "concurrency/schema/CacheLineAlignedSlot.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstring>

namespace derivean::engine::planetPersistence {
namespace {

// Slicing-by-8 lookup tables for standard CRC-32/ISO-HDLC (polynomial 0xEDB88320, docs/credits.md).
constexpr std::array<std::array<std::uint32_t, 256>, 8> buildCrc32Tables() noexcept {
    std::array<std::array<std::uint32_t, 256>, 8> tables{};
    for (std::uint32_t byteValue = 0U; byteValue < 256U; ++byteValue) {
        std::uint32_t entry = byteValue;
        for (int bitIndex = 0; bitIndex < 8; ++bitIndex) {
            entry = (entry & 1U) != 0U ? ((entry >> 1U) ^ 0xEDB88320U) : (entry >> 1U);
        }
        tables[0][byteValue] = entry;
    }
    for (std::uint32_t byteValue = 0U; byteValue < 256U; ++byteValue) {
        std::uint32_t current = tables[0][byteValue];
        for (std::size_t sliceIndex = 1U; sliceIndex < 8U; ++sliceIndex) {
            current = (current >> 8U) ^ tables[0][current & 0xFFU];
            tables[sliceIndex][byteValue] = current;
        }
    }
    return tables;
}

constexpr auto crc32Tables = buildCrc32Tables();

[[nodiscard]] std::uint32_t computeCrc32Slice(std::span<const std::uint8_t> bytes) noexcept {
    std::uint32_t remainder = 0xFFFFFFFFU;
    std::size_t index = 0U;
    while (index + 8U <= bytes.size()) {
        std::uint32_t lowWord = 0U;
        std::uint32_t highWord = 0U;
        std::memcpy(&lowWord, bytes.data() + index, sizeof(lowWord));
        std::memcpy(&highWord, bytes.data() + index + 4U, sizeof(highWord));
        lowWord ^= remainder;
        remainder = crc32Tables[7][lowWord & 0xFFU] ^ crc32Tables[6][(lowWord >> 8U) & 0xFFU] ^
                    crc32Tables[5][(lowWord >> 16U) & 0xFFU] ^ crc32Tables[4][(lowWord >> 24U) & 0xFFU] ^
                    crc32Tables[3][highWord & 0xFFU] ^ crc32Tables[2][(highWord >> 8U) & 0xFFU] ^
                    crc32Tables[1][(highWord >> 16U) & 0xFFU] ^ crc32Tables[0][(highWord >> 24U) & 0xFFU];
        index += 8U;
    }
    while (index < bytes.size()) {
        remainder = (remainder >> 8U) ^ crc32Tables[0][(remainder ^ bytes[index]) & 0xFFU];
        ++index;
    }
    return remainder ^ 0xFFFFFFFFU;
}

// Exact GF(2) CRC-32 combination (Adler / zlib crc32_combine, docs/credits.md).
[[nodiscard]] std::uint32_t multiplyGf2MatrixVector(const std::array<std::uint32_t, 32>& matrix,
                                                    std::uint32_t vector) noexcept {
    std::uint32_t sum = 0U;
    for (std::size_t bitIndex = 0U; vector != 0U && bitIndex < 32U; ++bitIndex, vector >>= 1U) {
        if ((vector & 1U) != 0U) {
            sum ^= matrix[bitIndex];
        }
    }
    return sum;
}

void squareGf2Matrix(std::array<std::uint32_t, 32>& squareOut, const std::array<std::uint32_t, 32>& matrix) noexcept {
    for (std::size_t bitIndex = 0U; bitIndex < 32U; ++bitIndex) {
        squareOut[bitIndex] = multiplyGf2MatrixVector(matrix, matrix[bitIndex]);
    }
}

[[nodiscard]] std::uint32_t combineCrc32Values(std::uint32_t firstChecksum, std::uint32_t secondChecksum,
                                               std::size_t secondByteLength) noexcept {
    if (secondByteLength == 0U) {
        return firstChecksum;
    }
    std::array<std::uint32_t, 32> oddMatrix{};
    std::array<std::uint32_t, 32> evenMatrix{};
    oddMatrix[0] = 0xEDB88320U;
    std::uint32_t rowBit = 1U;
    for (std::size_t rowIndex = 1U; rowIndex < 32U; ++rowIndex) {
        oddMatrix[rowIndex] = rowBit;
        rowBit <<= 1U;
    }
    squareGf2Matrix(evenMatrix, oddMatrix);
    squareGf2Matrix(oddMatrix, evenMatrix);

    std::uint32_t combined = firstChecksum;
    std::size_t remainingLength = secondByteLength;
    while (remainingLength > 0U) {
        squareGf2Matrix(evenMatrix, oddMatrix);
        if ((remainingLength & 1U) != 0U) {
            combined = multiplyGf2MatrixVector(evenMatrix, combined);
        }
        remainingLength >>= 1U;
        if (remainingLength == 0U) {
            break;
        }
        squareGf2Matrix(oddMatrix, evenMatrix);
        if ((remainingLength & 1U) != 0U) {
            combined = multiplyGf2MatrixVector(oddMatrix, combined);
        }
        remainingLength >>= 1U;
    }
    return combined ^ secondChecksum;
}

} // namespace

std::uint64_t computeArchiveChecksum(std::span<const std::uint8_t> bytes, core::WorkQueue* workQueue) {
    constexpr std::size_t parallelChecksumThresholdBytes = 256U * 1024U;
    if (workQueue == nullptr || workQueue->threadCount() <= 1U || bytes.size() < parallelChecksumThresholdBytes) {
        return static_cast<std::uint64_t>(computeCrc32Slice(bytes));
    }
    const std::size_t sliceCount = std::min<std::size_t>(workQueue->threadCount(), 8U);
    const std::size_t baseSliceBytes = bytes.size() / sliceCount;
    const std::size_t remainderBytes = bytes.size() % sliceCount;
    std::array<concurrency::CacheLineAlignedSlot<std::uint32_t>, 8> sliceChecksums{};
    std::array<std::size_t, 8> sliceOffsets{};
    std::array<std::size_t, 8> sliceLengths{};
    std::size_t cursor = 0U;
    for (std::size_t sliceIndex = 0U; sliceIndex < sliceCount; ++sliceIndex) {
        const std::size_t length = baseSliceBytes + (sliceIndex < remainderBytes ? 1U : 0U);
        sliceOffsets[sliceIndex] = cursor;
        sliceLengths[sliceIndex] = length;
        cursor += length;
    }
    workQueue->runBatch(sliceCount, [&](std::size_t sliceIndex) noexcept {
        sliceChecksums[sliceIndex].value =
            computeCrc32Slice(bytes.subspan(sliceOffsets[sliceIndex], sliceLengths[sliceIndex]));
    });
    std::uint32_t combined = sliceChecksums[0].value;
    for (std::size_t sliceIndex = 1U; sliceIndex < sliceCount; ++sliceIndex) {
        combined = combineCrc32Values(combined, sliceChecksums[sliceIndex].value, sliceLengths[sliceIndex]);
    }
    return static_cast<std::uint64_t>(combined);
}

} // namespace derivean::engine::planetPersistence
