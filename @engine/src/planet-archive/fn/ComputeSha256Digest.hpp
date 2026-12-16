#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::planetArchive {

using Sha256Digest = std::array<std::uint8_t, 32U>;

struct Sha256HashState {
    std::array<std::uint32_t, 8U> hashWords{
        0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U, 0xa54ff53aU, 0x510e527fU, 0x9b05688cU, 0x1f83d9abU, 0x5be0cd19U,
    };
    std::array<std::uint8_t, 64U> blockBuffer{};
    std::size_t bufferedByteCount = 0U;
    std::uint64_t totalByteCount = 0U;
};

void updateSha256Hash(Sha256HashState& state, std::span<const std::byte> data) noexcept;
void updateSha256Unsigned32(Sha256HashState& state, std::uint32_t value) noexcept;
void updateSha256Unsigned64(Sha256HashState& state, std::uint64_t value) noexcept;
void updateSha256Signed64(Sha256HashState& state, std::int64_t value) noexcept;
void updateSha256Float(Sha256HashState& state, float value) noexcept;
void updateSha256Double(Sha256HashState& state, double value) noexcept;
void updateSha256Floats(Sha256HashState& state, std::span<const float> values) noexcept;
void updateSha256Doubles(Sha256HashState& state, std::span<const double> values) noexcept;

[[nodiscard]] Sha256Digest finalizeSha256Hash(Sha256HashState state) noexcept;
[[nodiscard]] Sha256Digest computeSha256Digest(std::span<const std::byte> data) noexcept;
[[nodiscard]] bool isZeroSha256Digest(const Sha256Digest& digest) noexcept;

} // namespace derivean::engine::planetArchive
