#pragma once
#include "vector/schema/Vector3Double.hpp"
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::engine::planetArchive::number {

static_assert(sizeof(double) == sizeof(std::uint64_t) && std::numeric_limits<double>::is_iec559);
static_assert(sizeof(float) == sizeof(std::uint32_t) && std::numeric_limits<float>::is_iec559);

template <std::unsigned_integral Integer> void append(std::vector<std::byte>& bytes, Integer value) {
    const auto unsignedValue = static_cast<std::uint64_t>(value);
    for (std::size_t offset = 0; offset < sizeof(Integer); ++offset) {
        bytes.push_back(static_cast<std::byte>((unsignedValue >> (offset * 8u)) & 0xFFu));
    }
}

// Callers check the enclosing record length before reading any of its fixed-width fields.
template <std::unsigned_integral Integer> Integer take(std::span<const std::byte>& bytes) {
    std::uint64_t value = 0;
    for (std::size_t offset = 0; offset < sizeof(Integer); ++offset) {
        value |= std::to_integer<std::uint64_t>(bytes[offset]) << (offset * 8);
    }
    bytes = bytes.subspan(sizeof(Integer));
    return static_cast<Integer>(value);
}

inline void appendBinary32(std::vector<std::byte>& bytes, float value) {
    append(bytes, std::bit_cast<std::uint32_t>(value));
}

inline float takeBinary32(std::span<const std::byte>& bytes) {
    return std::bit_cast<float>(take<std::uint32_t>(bytes));
}

inline void appendBinary64(std::vector<std::byte>& bytes, double value) {
    append(bytes, std::bit_cast<std::uint64_t>(value));
}

inline double takeBinary64(std::span<const std::byte>& bytes) {
    return std::bit_cast<double>(take<std::uint64_t>(bytes));
}

inline void appendVector(std::vector<std::byte>& bytes, const core::Vector3Double& vector) {
    const auto& [coordinateX, coordinateY, coordinateZ] = vector;
    appendBinary64(bytes, coordinateX);
    appendBinary64(bytes, coordinateY);
    appendBinary64(bytes, coordinateZ);
}

inline core::Vector3Double takeVector(std::span<const std::byte>& bytes) {
    return {takeBinary64(bytes), takeBinary64(bytes), takeBinary64(bytes)};
}

} // namespace derivean::engine::planetArchive::number
