// Cohesive little-endian binary archive codec (349 lines): owns BinaryArchiveWriter and BinaryArchiveReader with
// bounds-checked scalar/vector encoding, constant-array tagging, and 4/8-byte lane shuffling for IEEE-754 floats.
#pragma once

#include "cache-hints/fn/NonTemporalStreamingCopy.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <expected>
#include <limits>
#include <span>
#include <string>
#include <type_traits>
#include <vector>

namespace derivean::engine::planetPersistence {

static_assert(std::endian::native == std::endian::little,
              "DeRivean binary persistence targets little-endian arm64 and x64 hosts.");
static_assert(sizeof(double) == 8U && sizeof(float) == 4U,
              "DeRivean binary persistence requires IEEE-754 32-bit float and 64-bit double.");

template <typename Element>
concept BinaryScalarType =
    std::is_trivially_copyable_v<Element> && (std::is_arithmetic_v<Element> || std::is_enum_v<Element>);

template <BinaryScalarType Element>
[[nodiscard]] inline bool areScalarValuesBitwiseEqual(Element left, Element right) noexcept {
    if constexpr (std::is_same_v<Element, double>) {
        return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
    } else if constexpr (std::is_same_v<Element, float>) {
        return std::bit_cast<std::uint32_t>(left) == std::bit_cast<std::uint32_t>(right);
    } else {
        return left == right;
    }
}

namespace detail {

inline void shuffleFourByteElements(const std::uint8_t* sourceBytes, std::uint8_t* destinationBytes,
                                    std::size_t elementCount) noexcept {
    for (std::size_t elementIndex = 0U; elementIndex < elementCount; ++elementIndex) {
        const std::uint8_t* const elementPointer = sourceBytes + (elementIndex * 4U);
        for (std::size_t lane = 0U; lane < 4U; ++lane) {
            destinationBytes[lane * elementCount + elementIndex] = elementPointer[lane];
        }
    }
}

inline void unshuffleFourByteElements(const std::uint8_t* sourceBytes, std::uint8_t* destinationBytes,
                                      std::size_t elementCount) noexcept {
    for (std::size_t elementIndex = 0U; elementIndex < elementCount; ++elementIndex) {
        std::uint32_t word = 0U;
        for (std::size_t lane = 0U; lane < 4U; ++lane) {
            word |= static_cast<std::uint32_t>(sourceBytes[lane * elementCount + elementIndex]) << (lane * 8U);
        }
        std::memcpy(destinationBytes + (elementIndex * 4U), &word, sizeof(word));
    }
}

inline void shuffleEightByteElements(const std::uint8_t* sourceBytes, std::uint8_t* destinationBytes,
                                     std::size_t elementCount) noexcept {
    for (std::size_t elementIndex = 0U; elementIndex < elementCount; ++elementIndex) {
        const std::uint8_t* const elementPointer = sourceBytes + (elementIndex * 8U);
        for (std::size_t lane = 0U; lane < 8U; ++lane) {
            destinationBytes[lane * elementCount + elementIndex] = elementPointer[lane];
        }
    }
}

inline void unshuffleEightByteElements(const std::uint8_t* sourceBytes, std::uint8_t* destinationBytes,
                                       std::size_t elementCount) noexcept {
    for (std::size_t elementIndex = 0U; elementIndex < elementCount; ++elementIndex) {
        std::uint64_t word = 0U;
        for (std::size_t lane = 0U; lane < 8U; ++lane) {
            word |= static_cast<std::uint64_t>(sourceBytes[lane * elementCount + elementIndex]) << (lane * 8U);
        }
        std::memcpy(destinationBytes + (elementIndex * 8U), &word, sizeof(word));
    }
}

} // namespace detail

class BinaryArchiveWriter final {
  public:
    explicit BinaryArchiveWriter(std::size_t initialCapacityBytes = 0U) {
        if (initialCapacityBytes > 0U) {
            buffer_.reserve(initialCapacityBytes);
        }
    }

    void writeBytes(std::span<const std::uint8_t> bytes) {
        if (bytes.empty()) {
            return;
        }
        const std::size_t previousSize = buffer_.size();
        buffer_.resize(previousSize + bytes.size());
        cacheHints::copyNonTemporalBytes(buffer_.data() + previousSize, bytes.data(), bytes.size());
    }

    template <BinaryScalarType Scalar> void writeScalar(Scalar value) {
        const std::size_t previousSize = buffer_.size();
        buffer_.resize(previousSize + sizeof(Scalar));
        std::memcpy(buffer_.data() + previousSize, &value, sizeof(Scalar));
    }

    void writeBoolean(bool value) {
        writeScalar<std::uint8_t>(value ? 1U : 0U);
    }

    void writeVector3Double(const core::Vector3Double& vector) {
        writeScalar(vector.coordinateX);
        writeScalar(vector.coordinateY);
        writeScalar(vector.coordinateZ);
    }

    template <std::size_t Count> void writeFixedByteArray(const std::array<std::uint8_t, Count>& array) {
        writeBytes(std::span<const std::uint8_t>{array.data(), array.size()});
    }

    template <std::size_t Count> void writeFixedCharacterArray(const std::array<char, Count>& array) {
        const std::size_t previousSize = buffer_.size();
        buffer_.resize(previousSize + array.size());
        std::memcpy(buffer_.data() + previousSize, array.data(), array.size());
    }

    template <BinaryScalarType Element> void writeNumericVector(const std::vector<Element>& values) {
        if (values.empty()) {
            writeScalar<std::uint8_t>(0U);
            return;
        }
        const Element firstValue = values[0];
        bool allBitIdentical = true;
        for (std::size_t index = 1U; index < values.size(); ++index) {
            if (!areScalarValuesBitwiseEqual(values[index], firstValue)) {
                allBitIdentical = false;
                break;
            }
        }
        if (allBitIdentical) {
            writeScalar<std::uint8_t>(1U);
            writeScalar<std::uint64_t>(static_cast<std::uint64_t>(values.size()));
            writeScalar(firstValue);
            return;
        }
        const std::size_t byteCount = values.size() * sizeof(Element);
        if constexpr (sizeof(Element) == 4U && std::is_floating_point_v<Element>) {
            if (values.size() >= 32U && values.size() <= 4096U) {
                writeScalar<std::uint8_t>(3U);
                writeScalar<std::uint64_t>(static_cast<std::uint64_t>(values.size()));
                const std::size_t previousSize = buffer_.size();
                buffer_.resize(previousSize + byteCount);
                detail::shuffleFourByteElements(reinterpret_cast<const std::uint8_t*>(values.data()),
                                                buffer_.data() + previousSize, values.size());
                return;
            }
        }
        if constexpr (sizeof(Element) == 8U) {
            if (values.size() >= 1024U) {
                writeScalar<std::uint8_t>(3U);
                writeScalar<std::uint64_t>(static_cast<std::uint64_t>(values.size()));
                const std::size_t previousSize = buffer_.size();
                buffer_.resize(previousSize + byteCount);
                detail::shuffleEightByteElements(reinterpret_cast<const std::uint8_t*>(values.data()),
                                                 buffer_.data() + previousSize, values.size());
                return;
            }
        }
        writeScalar<std::uint8_t>(2U);
        writeScalar<std::uint64_t>(static_cast<std::uint64_t>(values.size()));
        const std::size_t previousSize = buffer_.size();
        buffer_.resize(previousSize + byteCount);
        cacheHints::copyNonTemporalBytes(buffer_.data() + previousSize, values.data(), byteCount);
    }

    void writeZeroPadding(std::size_t byteCount) {
        if (byteCount > 0U) {
            buffer_.resize(buffer_.size() + byteCount, 0U);
        }
    }

    [[nodiscard]] std::size_t sizeBytes() const noexcept {
        return buffer_.size();
    }

    [[nodiscard]] std::span<const std::uint8_t> bytes() const noexcept {
        return buffer_;
    }

    [[nodiscard]] std::vector<std::uint8_t> takeBuffer() noexcept {
        return std::move(buffer_);
    }

  private:
    std::vector<std::uint8_t> buffer_{};
};

class BinaryArchiveReader final {
  public:
    explicit BinaryArchiveReader(std::span<const std::uint8_t> bytes) noexcept : bytes_(bytes) {
    }

    [[nodiscard]] std::size_t offsetBytes() const noexcept {
        return offsetBytes_;
    }

    [[nodiscard]] std::size_t remainingBytes() const noexcept {
        return bytes_.size() - offsetBytes_;
    }

    [[nodiscard]] std::expected<void, std::string> readBytes(std::span<std::uint8_t> destination) {
        if (destination.size() > remainingBytes()) {
            return std::unexpected("Unexpected end of binary archive payload");
        }
        if (!destination.empty()) {
            std::memcpy(destination.data(), bytes_.data() + offsetBytes_, destination.size());
            offsetBytes_ += destination.size();
        }
        return {};
    }

    [[nodiscard]] std::expected<std::span<const std::uint8_t>, std::string> readSlice(std::size_t byteCount) {
        if (byteCount > remainingBytes()) {
            return std::unexpected("Unexpected end of binary archive payload");
        }
        const std::span<const std::uint8_t> slice = bytes_.subspan(offsetBytes_, byteCount);
        offsetBytes_ += byteCount;
        return slice;
    }

    template <BinaryScalarType Scalar> [[nodiscard]] std::expected<void, std::string> readScalar(Scalar& valueOut) {
        if (sizeof(Scalar) > remainingBytes()) {
            return std::unexpected("Unexpected end of binary archive while reading scalar");
        }
        std::memcpy(&valueOut, bytes_.data() + offsetBytes_, sizeof(Scalar));
        offsetBytes_ += sizeof(Scalar);
        return {};
    }

    [[nodiscard]] std::expected<void, std::string> readBoolean(bool& valueOut) {
        std::uint8_t encoded = 0U;
        if (auto status = readScalar(encoded); !status) {
            return status;
        }
        if (encoded > 1U) {
            return std::unexpected("Corrupt boolean encoding in binary archive");
        }
        valueOut = encoded != 0U;
        return {};
    }

    [[nodiscard]] std::expected<void, std::string> readVector3Double(core::Vector3Double& vectorOut) {
        if (auto status = readScalar(vectorOut.coordinateX); !status) {
            return status;
        }
        if (auto status = readScalar(vectorOut.coordinateY); !status) {
            return status;
        }
        return readScalar(vectorOut.coordinateZ);
    }

    template <std::size_t Count>
    [[nodiscard]] std::expected<void, std::string> readFixedByteArray(std::array<std::uint8_t, Count>& arrayOut) {
        return readBytes(std::span<std::uint8_t>{arrayOut.data(), arrayOut.size()});
    }

    template <std::size_t Count>
    [[nodiscard]] std::expected<void, std::string> readFixedCharacterArray(std::array<char, Count>& arrayOut) {
        if (arrayOut.size() > remainingBytes()) {
            return std::unexpected("Unexpected end of binary archive while reading character array");
        }
        std::memcpy(arrayOut.data(), bytes_.data() + offsetBytes_, arrayOut.size());
        offsetBytes_ += arrayOut.size();
        return {};
    }

    template <BinaryScalarType Element>
    [[nodiscard]] std::expected<void, std::string> readNumericVector(std::vector<Element>& valuesOut,
                                                                     std::uint64_t maximumElementCount) {
        std::uint8_t encodingKind = 0U;
        if (auto status = readScalar(encodingKind); !status) {
            return status;
        }
        if (encodingKind == 0U) {
            valuesOut.clear();
            return {};
        }
        std::uint64_t elementCount = 0U;
        if (auto status = readScalar(elementCount); !status) {
            return status;
        }
        if (elementCount > maximumElementCount ||
            elementCount > (std::numeric_limits<std::size_t>::max() / sizeof(Element))) {
            return std::unexpected("Binary archive array length exceeds allowed limit");
        }
        if (encodingKind == 1U) {
            Element constantValue{};
            if (auto status = readScalar(constantValue); !status) {
                return status;
            }
            valuesOut.assign(static_cast<std::size_t>(elementCount), constantValue);
            return {};
        }
        const std::size_t byteCount = static_cast<std::size_t>(elementCount) * sizeof(Element);
        if (byteCount > remainingBytes()) {
            return std::unexpected("Truncated numeric array in binary archive");
        }
        if (encodingKind == 2U) {
            valuesOut.resize(static_cast<std::size_t>(elementCount));
            if (byteCount > 0U) {
                std::memcpy(valuesOut.data(), bytes_.data() + offsetBytes_, byteCount);
                offsetBytes_ += byteCount;
            }
            return {};
        }
        if constexpr (sizeof(Element) == 4U && std::is_floating_point_v<Element>) {
            if (encodingKind == 3U) {
                valuesOut.resize(static_cast<std::size_t>(elementCount));
                detail::unshuffleFourByteElements(bytes_.data() + offsetBytes_,
                                                  reinterpret_cast<std::uint8_t*>(valuesOut.data()),
                                                  static_cast<std::size_t>(elementCount));
                offsetBytes_ += byteCount;
                return {};
            }
        }
        if constexpr (sizeof(Element) == 8U) {
            if (encodingKind == 3U) {
                valuesOut.resize(static_cast<std::size_t>(elementCount));
                detail::unshuffleEightByteElements(bytes_.data() + offsetBytes_,
                                                   reinterpret_cast<std::uint8_t*>(valuesOut.data()),
                                                   static_cast<std::size_t>(elementCount));
                offsetBytes_ += byteCount;
                return {};
            }
        }
        return std::unexpected("Corrupt numeric array encoding kind in binary archive");
    }

  private:
    std::span<const std::uint8_t> bytes_{};
    std::size_t offsetBytes_ = 0U;
};

} // namespace derivean::engine::planetPersistence
