#include "planet-persistence/fn/ArchiveChecksums.hpp"

#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"

#include <array>
#include <bit>
#include <cstddef>
#include <cstring>

namespace derivean::engine::planetPersistence {
namespace {

// NIST FIPS 180-4 Section 4.2.2 SHA-256 round constants (docs/credits.md).
constexpr std::array<std::uint32_t, 64> sha256RoundConstants{
    0x428A2F98U, 0x71374491U, 0xB5C0FBCFU, 0xE9B5DBA5U, 0x3956C25BU, 0x59F111F1U, 0x923F82A4U, 0xAB1C5ED5U,
    0xD807AA98U, 0x12835B01U, 0x243185BEU, 0x550C7DC3U, 0x72BE5D74U, 0x80DEB1FEU, 0x9BDC06A7U, 0xC19BF174U,
    0xE49B69C1U, 0xEFBE4786U, 0x0FC19DC6U, 0x240CA1CCU, 0x2DE92C6FU, 0x4A7484AAU, 0x5CB0A9DCU, 0x76F988DAU,
    0x983E5152U, 0xA831C66DU, 0xB00327C8U, 0xBF597FC7U, 0xC6E00BF3U, 0xD5A79147U, 0x06CA6351U, 0x14292967U,
    0x27B70A85U, 0x2E1B2138U, 0x4D2C6DFCU, 0x53380D13U, 0x650A7354U, 0x766A0ABBU, 0x81C2C92EU, 0x92722C85U,
    0xA2BFE8A1U, 0xA81A664BU, 0xC24B8B70U, 0xC76C51A3U, 0xD192E819U, 0xD6990624U, 0xF40E3585U, 0x106AA070U,
    0x19A4C116U, 0x1E376C08U, 0x2748774CU, 0x34B0BCB5U, 0x391C0CB3U, 0x4ED8AA4AU, 0x5B9CCA4FU, 0x682E6FF3U,
    0x748F82EEU, 0x78A5636FU, 0x84C87814U, 0x8CC70208U, 0x90BEFFFAU, 0xA4506CEBU, 0xBEF9A3F7U, 0xC67178F2U,
};

[[nodiscard]] constexpr std::uint32_t loadBigEndianWord32(const std::uint8_t* bytes) noexcept {
    return (static_cast<std::uint32_t>(bytes[0]) << 24U) | (static_cast<std::uint32_t>(bytes[1]) << 16U) |
           (static_cast<std::uint32_t>(bytes[2]) << 8U) | static_cast<std::uint32_t>(bytes[3]);
}

void compressSha256Block(std::array<std::uint32_t, 8>& state, const std::uint8_t* block) noexcept {
    std::array<std::uint32_t, 64> schedule{};
    for (std::size_t wordIndex = 0U; wordIndex < 16U; ++wordIndex) {
        schedule[wordIndex] = loadBigEndianWord32(block + (wordIndex * 4U));
    }
    for (std::size_t wordIndex = 16U; wordIndex < 64U; ++wordIndex) {
        const std::uint32_t previousFifteen = schedule[wordIndex - 15U];
        const std::uint32_t previousTwo = schedule[wordIndex - 2U];
        const std::uint32_t sigmaZero =
            std::rotr(previousFifteen, 7U) ^ std::rotr(previousFifteen, 18U) ^ (previousFifteen >> 3U);
        const std::uint32_t sigmaOne = std::rotr(previousTwo, 17U) ^ std::rotr(previousTwo, 19U) ^ (previousTwo >> 10U);
        schedule[wordIndex] = schedule[wordIndex - 16U] + sigmaZero + schedule[wordIndex - 7U] + sigmaOne;
    }

    std::uint32_t workingA = state[0];
    std::uint32_t workingB = state[1];
    std::uint32_t workingC = state[2];
    std::uint32_t workingD = state[3];
    std::uint32_t workingE = state[4];
    std::uint32_t workingF = state[5];
    std::uint32_t workingG = state[6];
    std::uint32_t workingH = state[7];

    for (std::size_t roundIndex = 0U; roundIndex < 64U; ++roundIndex) {
        const std::uint32_t upperSigmaOne =
            std::rotr(workingE, 6U) ^ std::rotr(workingE, 11U) ^ std::rotr(workingE, 25U);
        const std::uint32_t chooseValue = (workingE & workingF) ^ ((~workingE) & workingG);
        const std::uint32_t temporaryOne =
            workingH + upperSigmaOne + chooseValue + sha256RoundConstants[roundIndex] + schedule[roundIndex];
        const std::uint32_t upperSigmaZero =
            std::rotr(workingA, 2U) ^ std::rotr(workingA, 13U) ^ std::rotr(workingA, 22U);
        const std::uint32_t majorityValue = (workingA & workingB) ^ (workingA & workingC) ^ (workingB & workingC);
        const std::uint32_t temporaryTwo = upperSigmaZero + majorityValue;

        workingH = workingG;
        workingG = workingF;
        workingF = workingE;
        workingE = workingD + temporaryOne;
        workingD = workingC;
        workingC = workingB;
        workingB = workingA;
        workingA = temporaryOne + temporaryTwo;
    }

    state[0] += workingA;
    state[1] += workingB;
    state[2] += workingC;
    state[3] += workingD;
    state[4] += workingE;
    state[5] += workingF;
    state[6] += workingG;
    state[7] += workingH;
}

} // namespace

std::array<std::uint8_t, 32> computeSha256Digest(std::span<const std::uint8_t> bytes) noexcept {
    std::array<std::uint32_t, 8> state{
        0x6A09E667U, 0xBB67AE85U, 0x3C6EF372U, 0xA54FF53AU, 0x510E527FU, 0x9B05688CU, 0x1F83D9ABU, 0x5BE0CD19U,
    };

    std::size_t offsetBytes = 0U;
    while (bytes.size() - offsetBytes >= 64U) {
        compressSha256Block(state, bytes.data() + offsetBytes);
        offsetBytes += 64U;
    }

    std::array<std::uint8_t, 128> finalBlocks{};
    const std::size_t trailingBytes = bytes.size() - offsetBytes;
    if (trailingBytes > 0U) {
        std::memcpy(finalBlocks.data(), bytes.data() + offsetBytes, trailingBytes);
    }
    finalBlocks[trailingBytes] = 0x80U;
    const std::size_t finalLengthBytes = (trailingBytes < 56U) ? 64U : 128U;
    const std::uint64_t totalBitCount = static_cast<std::uint64_t>(bytes.size()) * 8ULL;
    for (std::size_t byteIndex = 0U; byteIndex < 8U; ++byteIndex) {
        finalBlocks[finalLengthBytes - 8U + byteIndex] =
            static_cast<std::uint8_t>((totalBitCount >> ((7U - byteIndex) * 8U)) & 0xFFU);
    }

    compressSha256Block(state, finalBlocks.data());
    if (finalLengthBytes == 128U) {
        compressSha256Block(state, finalBlocks.data() + 64U);
    }

    std::array<std::uint8_t, 32> digest{};
    for (std::size_t wordIndex = 0U; wordIndex < 8U; ++wordIndex) {
        const std::uint32_t word = state[wordIndex];
        digest[wordIndex * 4U] = static_cast<std::uint8_t>((word >> 24U) & 0xFFU);
        digest[wordIndex * 4U + 1U] = static_cast<std::uint8_t>((word >> 16U) & 0xFFU);
        digest[wordIndex * 4U + 2U] = static_cast<std::uint8_t>((word >> 8U) & 0xFFU);
        digest[wordIndex * 4U + 3U] = static_cast<std::uint8_t>(word & 0xFFU);
    }
    return digest;
}

std::string formatSha256Hexadecimal(const std::array<std::uint8_t, 32>& digest) {
    static constexpr char hexadecimalDigits[] = "0123456789abcdef";
    std::string formatted;
    formatted.reserve(64U);
    for (const std::uint8_t byte : digest) {
        const unsigned int byteValue = static_cast<unsigned int>(byte);
        formatted.push_back(hexadecimalDigits[(byteValue >> 4U) & 0x0FU]);
        formatted.push_back(hexadecimalDigits[byteValue & 0x0FU]);
    }
    return formatted;
}

std::array<std::uint8_t, 32> computePlanetIdentityHash(const planetRun::Configuration& configuration,
                                                       std::uint32_t simulationVersion,
                                                       std::uint32_t initializationVersion) {
    BinaryArchiveWriter writer(128U);
    writer.writeScalar(simulationVersion);
    writer.writeScalar(initializationVersion);
    writer.writeScalar(configuration.seed);
    writer.writeScalar<std::uint32_t>(configuration.surfaceRefinements);
    writer.writeScalar(configuration.stepCount);
    writer.writeScalar(configuration.mixingAmplitude);
    writer.writeScalar(configuration.massKilograms);
    writer.writeScalar(configuration.ironMassFraction);
    writer.writeScalar(configuration.potentialTemperatureKelvin);
    writer.writeBoolean(configuration.enableAtmosphere);
    writer.writeBoolean(configuration.enableBiosphere);
    writer.writeScalar(static_cast<std::uint8_t>(configuration.initializationMode));
    return computeSha256Digest(writer.bytes());
}

} // namespace derivean::engine::planetPersistence
