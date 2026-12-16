#include "planet-archive/fn/ComputeSha256Digest.hpp"

#include <algorithm>
#include <bit>
#include <cstring>

namespace derivean::engine::planetArchive {
namespace {

// FIPS PUB 180-4 (2015), Section 4.2.2 SHA-256 round constants.
constexpr std::array<std::uint32_t, 64U> sha256RoundConstants{
    0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U, 0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
    0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U, 0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
    0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU, 0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
    0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U, 0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
    0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U, 0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
    0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U, 0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
    0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U, 0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
    0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U, 0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U,
};

void compressSha256Block(std::array<std::uint32_t, 8U>& hashWords, const std::uint8_t* block) noexcept {
    std::array<std::uint32_t, 64U> schedule{};
    for (std::size_t wordIndex = 0U; wordIndex < 16U; ++wordIndex) {
        const std::size_t byteOffset = wordIndex * 4U;
        schedule[wordIndex] = (static_cast<std::uint32_t>(block[byteOffset]) << 24U) |
                              (static_cast<std::uint32_t>(block[byteOffset + 1U]) << 16U) |
                              (static_cast<std::uint32_t>(block[byteOffset + 2U]) << 8U) |
                              static_cast<std::uint32_t>(block[byteOffset + 3U]);
    }
    for (std::size_t wordIndex = 16U; wordIndex < 64U; ++wordIndex) {
        const std::uint32_t previousFifteen = schedule[wordIndex - 15U];
        const std::uint32_t previousTwo = schedule[wordIndex - 2U];
        const std::uint32_t smallSigmaZero =
            std::rotr(previousFifteen, 7) ^ std::rotr(previousFifteen, 18) ^ (previousFifteen >> 3U);
        const std::uint32_t smallSigmaOne =
            std::rotr(previousTwo, 17) ^ std::rotr(previousTwo, 19) ^ (previousTwo >> 10U);
        schedule[wordIndex] = schedule[wordIndex - 16U] + smallSigmaZero + schedule[wordIndex - 7U] + smallSigmaOne;
    }

    std::uint32_t workingA = hashWords[0U];
    std::uint32_t workingB = hashWords[1U];
    std::uint32_t workingC = hashWords[2U];
    std::uint32_t workingD = hashWords[3U];
    std::uint32_t workingE = hashWords[4U];
    std::uint32_t workingF = hashWords[5U];
    std::uint32_t workingG = hashWords[6U];
    std::uint32_t workingH = hashWords[7U];

    for (std::size_t roundIndex = 0U; roundIndex < 64U; ++roundIndex) {
        const std::uint32_t capitalSigmaOne =
            std::rotr(workingE, 6) ^ std::rotr(workingE, 11) ^ std::rotr(workingE, 25);
        const std::uint32_t chooseWord = (workingE & workingF) ^ ((~workingE) & workingG);
        const std::uint32_t temporaryOne =
            workingH + capitalSigmaOne + chooseWord + sha256RoundConstants[roundIndex] + schedule[roundIndex];
        const std::uint32_t capitalSigmaZero =
            std::rotr(workingA, 2) ^ std::rotr(workingA, 13) ^ std::rotr(workingA, 22);
        const std::uint32_t majorityWord = (workingA & workingB) ^ (workingA & workingC) ^ (workingB & workingC);
        const std::uint32_t temporaryTwo = capitalSigmaZero + majorityWord;

        workingH = workingG;
        workingG = workingF;
        workingF = workingE;
        workingE = workingD + temporaryOne;
        workingD = workingC;
        workingC = workingB;
        workingB = workingA;
        workingA = temporaryOne + temporaryTwo;
    }

    hashWords[0U] += workingA;
    hashWords[1U] += workingB;
    hashWords[2U] += workingC;
    hashWords[3U] += workingD;
    hashWords[4U] += workingE;
    hashWords[5U] += workingF;
    hashWords[6U] += workingG;
    hashWords[7U] += workingH;
}

} // namespace

void updateSha256Hash(Sha256HashState& state, std::span<const std::byte> data) noexcept {
    if (data.empty()) {
        return;
    }
    const auto* inputBytes = reinterpret_cast<const std::uint8_t*>(data.data());
    std::size_t remainingBytes = data.size();
    state.totalByteCount += static_cast<std::uint64_t>(remainingBytes);

    if (state.bufferedByteCount > 0U) {
        const std::size_t copyBytes = std::min(remainingBytes, 64U - state.bufferedByteCount);
        std::memcpy(state.blockBuffer.data() + state.bufferedByteCount, inputBytes, copyBytes);
        state.bufferedByteCount += copyBytes;
        inputBytes += copyBytes;
        remainingBytes -= copyBytes;
        if (state.bufferedByteCount == 64U) {
            compressSha256Block(state.hashWords, state.blockBuffer.data());
            state.bufferedByteCount = 0U;
        }
    }
    while (remainingBytes >= 64U) {
        compressSha256Block(state.hashWords, inputBytes);
        inputBytes += 64U;
        remainingBytes -= 64U;
    }
    if (remainingBytes > 0U) {
        std::memcpy(state.blockBuffer.data(), inputBytes, remainingBytes);
        state.bufferedByteCount = remainingBytes;
    }
}

void updateSha256Unsigned32(Sha256HashState& state, std::uint32_t value) noexcept {
    const std::array<std::byte, 4U> bytes{
        static_cast<std::byte>(value & 0xFFU),
        static_cast<std::byte>((value >> 8U) & 0xFFU),
        static_cast<std::byte>((value >> 16U) & 0xFFU),
        static_cast<std::byte>((value >> 24U) & 0xFFU),
    };
    updateSha256Hash(state, bytes);
}

void updateSha256Unsigned64(Sha256HashState& state, std::uint64_t value) noexcept {
    std::array<std::byte, 8U> bytes{};
    for (std::size_t index = 0U; index < 8U; ++index) {
        bytes[index] = static_cast<std::byte>((value >> (index * 8U)) & 0xFFU);
    }
    updateSha256Hash(state, bytes);
}

void updateSha256Signed64(Sha256HashState& state, std::int64_t value) noexcept {
    updateSha256Unsigned64(state, std::bit_cast<std::uint64_t>(value));
}

void updateSha256Float(Sha256HashState& state, float value) noexcept {
    updateSha256Unsigned32(state, std::bit_cast<std::uint32_t>(value));
}

void updateSha256Double(Sha256HashState& state, double value) noexcept {
    updateSha256Unsigned64(state, std::bit_cast<std::uint64_t>(value));
}

void updateSha256Floats(Sha256HashState& state, std::span<const float> values) noexcept {
    if constexpr (std::endian::native == std::endian::little) {
        updateSha256Hash(state, std::as_bytes(values));
    } else {
        for (const float value : values) {
            updateSha256Float(state, value);
        }
    }
}

void updateSha256Doubles(Sha256HashState& state, std::span<const double> values) noexcept {
    if constexpr (std::endian::native == std::endian::little) {
        updateSha256Hash(state, std::as_bytes(values));
    } else {
        for (const double value : values) {
            updateSha256Double(state, value);
        }
    }
}

Sha256Digest finalizeSha256Hash(Sha256HashState state) noexcept {
    const std::uint64_t totalBitCount = state.totalByteCount * 8U;
    state.blockBuffer[state.bufferedByteCount++] = 0x80U;
    if (state.bufferedByteCount > 56U) {
        std::memset(state.blockBuffer.data() + state.bufferedByteCount, 0, 64U - state.bufferedByteCount);
        compressSha256Block(state.hashWords, state.blockBuffer.data());
        state.bufferedByteCount = 0U;
    }
    std::memset(state.blockBuffer.data() + state.bufferedByteCount, 0, 56U - state.bufferedByteCount);
    for (std::size_t index = 0U; index < 8U; ++index) {
        state.blockBuffer[56U + index] = static_cast<std::uint8_t>((totalBitCount >> ((7U - index) * 8U)) & 0xFFU);
    }
    compressSha256Block(state.hashWords, state.blockBuffer.data());

    Sha256Digest digest{};
    for (std::size_t wordIndex = 0U; wordIndex < 8U; ++wordIndex) {
        const std::uint32_t word = state.hashWords[wordIndex];
        digest[wordIndex * 4U] = static_cast<std::uint8_t>((word >> 24U) & 0xFFU);
        digest[wordIndex * 4U + 1U] = static_cast<std::uint8_t>((word >> 16U) & 0xFFU);
        digest[wordIndex * 4U + 2U] = static_cast<std::uint8_t>((word >> 8U) & 0xFFU);
        digest[wordIndex * 4U + 3U] = static_cast<std::uint8_t>(word & 0xFFU);
    }
    return digest;
}

Sha256Digest computeSha256Digest(std::span<const std::byte> data) noexcept {
    Sha256HashState state{};
    updateSha256Hash(state, data);
    return finalizeSha256Hash(state);
}

bool isZeroSha256Digest(const Sha256Digest& digest) noexcept {
    return std::ranges::all_of(digest, [](std::uint8_t byteValue) {
        return byteValue == 0U;
    });
}

} // namespace derivean::engine::planetArchive
