#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::test {

// Deterministic FIPS 180-4 SHA-256 helper for Lighthouse binary geometry integrity digests.
[[nodiscard]] inline std::uint32_t rotateRightUnsigned32(std::uint32_t value, std::uint32_t shiftBits) noexcept {
    return (value >> shiftBits) | (value << (32U - shiftBits));
}

[[nodiscard]] inline std::string computeSha256HexadecimalFromBytes(std::span<const std::uint8_t> messageBytes) {
    static constexpr std::array<std::uint32_t, 64> roundConstants{
        0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U, 0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
        0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U, 0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
        0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU, 0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
        0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U, 0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
        0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U, 0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
        0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U, 0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
        0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U, 0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
        0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U, 0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U,
    };

    std::array<std::uint32_t, 8> hashState{
        0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U, 0xa54ff53aU, 0x510e527fU, 0x9b05688cU, 0x1f83d9abU, 0x5be0cd19U,
    };

    const auto compressBlock = [&](const std::uint8_t* blockData) noexcept {
        std::array<std::uint32_t, 64> messageSchedule{};
        for (std::size_t wordIndex = 0U; wordIndex < 16U; ++wordIndex) {
            const std::size_t byteOffset = wordIndex * 4U;
            messageSchedule[wordIndex] = (static_cast<std::uint32_t>(blockData[byteOffset]) << 24U) |
                                         (static_cast<std::uint32_t>(blockData[byteOffset + 1U]) << 16U) |
                                         (static_cast<std::uint32_t>(blockData[byteOffset + 2U]) << 8U) |
                                         static_cast<std::uint32_t>(blockData[byteOffset + 3U]);
        }
        for (std::size_t wordIndex = 16U; wordIndex < 64U; ++wordIndex) {
            const std::uint32_t previousWordFifteen = messageSchedule[wordIndex - 15U];
            const std::uint32_t previousWordTwo = messageSchedule[wordIndex - 2U];
            const std::uint32_t sigmaZero = rotateRightUnsigned32(previousWordFifteen, 7U) ^
                                            rotateRightUnsigned32(previousWordFifteen, 18U) ^
                                            (previousWordFifteen >> 3U);
            const std::uint32_t sigmaOne = rotateRightUnsigned32(previousWordTwo, 17U) ^
                                           rotateRightUnsigned32(previousWordTwo, 19U) ^ (previousWordTwo >> 10U);
            messageSchedule[wordIndex] =
                messageSchedule[wordIndex - 16U] + sigmaZero + messageSchedule[wordIndex - 7U] + sigmaOne;
        }

        std::uint32_t workingWordA = hashState[0];
        std::uint32_t workingWordB = hashState[1];
        std::uint32_t workingWordC = hashState[2];
        std::uint32_t workingWordD = hashState[3];
        std::uint32_t workingWordE = hashState[4];
        std::uint32_t workingWordF = hashState[5];
        std::uint32_t workingWordG = hashState[6];
        std::uint32_t workingWordH = hashState[7];

        for (std::size_t roundIndex = 0U; roundIndex < 64U; ++roundIndex) {
            const std::uint32_t bigSigmaOne = rotateRightUnsigned32(workingWordE, 6U) ^
                                              rotateRightUnsigned32(workingWordE, 11U) ^
                                              rotateRightUnsigned32(workingWordE, 25U);
            const std::uint32_t chooseWord = (workingWordE & workingWordF) ^ ((~workingWordE) & workingWordG);
            const std::uint32_t temporaryOne =
                workingWordH + bigSigmaOne + chooseWord + roundConstants[roundIndex] + messageSchedule[roundIndex];
            const std::uint32_t bigSigmaZero = rotateRightUnsigned32(workingWordA, 2U) ^
                                               rotateRightUnsigned32(workingWordA, 13U) ^
                                               rotateRightUnsigned32(workingWordA, 22U);
            const std::uint32_t majorityWord =
                (workingWordA & workingWordB) ^ (workingWordA & workingWordC) ^ (workingWordB & workingWordC);
            const std::uint32_t temporaryTwo = bigSigmaZero + majorityWord;

            workingWordH = workingWordG;
            workingWordG = workingWordF;
            workingWordF = workingWordE;
            workingWordE = workingWordD + temporaryOne;
            workingWordD = workingWordC;
            workingWordC = workingWordB;
            workingWordB = workingWordA;
            workingWordA = temporaryOne + temporaryTwo;
        }

        hashState[0] += workingWordA;
        hashState[1] += workingWordB;
        hashState[2] += workingWordC;
        hashState[3] += workingWordD;
        hashState[4] += workingWordE;
        hashState[5] += workingWordF;
        hashState[6] += workingWordG;
        hashState[7] += workingWordH;
    };

    const std::size_t fullBlockCount = messageBytes.size() / 64U;
    for (std::size_t blockIndex = 0U; blockIndex < fullBlockCount; ++blockIndex) {
        compressBlock(messageBytes.data() + blockIndex * 64U);
    }

    const std::size_t remainderLength = messageBytes.size() % 64U;
    std::array<std::uint8_t, 128> finalBlocks{};
    for (std::size_t byteIndex = 0U; byteIndex < remainderLength; ++byteIndex) {
        finalBlocks[byteIndex] = messageBytes[fullBlockCount * 64U + byteIndex];
    }
    finalBlocks[remainderLength] = 0x80U;
    const std::size_t totalFinalBlockBytes = (remainderLength + 1U + 8U <= 64U) ? 64U : 128U;
    const std::uint64_t messageLengthBits = static_cast<std::uint64_t>(messageBytes.size()) * 8ULL;
    for (std::size_t lengthByteIndex = 0U; lengthByteIndex < 8U; ++lengthByteIndex) {
        finalBlocks[totalFinalBlockBytes - 8U + lengthByteIndex] =
            static_cast<std::uint8_t>((messageLengthBits >> (56U - lengthByteIndex * 8U)) & 0xffULL);
    }
    compressBlock(finalBlocks.data());
    if (totalFinalBlockBytes == 128U) {
        compressBlock(finalBlocks.data() + 64U);
    }

    static constexpr char hexadecimalDigits[] = "0123456789abcdef";
    std::string digest(64U, '0');
    for (std::size_t wordIndex = 0U; wordIndex < 8U; ++wordIndex) {
        const std::uint32_t wordValue = hashState[wordIndex];
        for (std::size_t nibbleIndex = 0U; nibbleIndex < 8U; ++nibbleIndex) {
            const std::uint32_t nibble = (wordValue >> (28U - nibbleIndex * 4U)) & 0x0fU;
            digest[wordIndex * 8U + nibbleIndex] = hexadecimalDigits[nibble];
        }
    }
    return digest;
}

[[nodiscard]] inline std::optional<std::string> computeSha256HexadecimalFromFile(
    const std::filesystem::path& filePath) {
    std::FILE* fileHandle = std::fopen(filePath.string().c_str(), "rb");
    if (fileHandle == nullptr) {
        return std::nullopt;
    }
    std::vector<std::uint8_t> fileBytes;
    std::array<std::uint8_t, 65536> readBuffer{};
    while (true) {
        const std::size_t bytesRead = std::fread(readBuffer.data(), 1U, readBuffer.size(), fileHandle);
        if (bytesRead > 0U) {
            fileBytes.insert(fileBytes.end(), readBuffer.begin(),
                             readBuffer.begin() + static_cast<std::ptrdiff_t>(bytesRead));
        }
        if (bytesRead < readBuffer.size()) {
            const bool readFailed = std::ferror(fileHandle) != 0;
            std::fclose(fileHandle);
            if (readFailed) {
                return std::nullopt;
            }
            break;
        }
    }
    return computeSha256HexadecimalFromBytes(fileBytes);
}

} // namespace derivean::simulation::test
