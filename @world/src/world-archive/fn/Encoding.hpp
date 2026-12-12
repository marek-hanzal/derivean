#pragma once

#include "world-archive/fn/InventoryFields.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <limits>
#include <span>
#include <stdexcept>

namespace derivean::world::archive {

static_assert(std::endian::native == std::endian::little && sizeof(std::size_t) == 8 && sizeof(unsigned) == 4 &&
              sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);

inline void require(bool valid, const char* message) {
    if (!valid) {
        throw std::runtime_error(message);
    }
}

template <class Type>
inline constexpr bool plainNumber = std::is_same_v<Type, QuantityCount> || std::is_same_v<Type, double> ||
                                    (std::is_unsigned_v<Type> && !std::is_same_v<Type, bool>);

template <class Type> constexpr unsigned maximumTag() {
    if constexpr (std::is_same_v<Type, MaterialState>) {
        return static_cast<unsigned>(MaterialState::Mixture);
    } else if constexpr (std::is_same_v<Type, Division>) {
        return static_cast<unsigned>(Division::Depth);
    } else {
        static_assert(std::is_same_v<Type, bool>, "Declare the serialized tag range");
        return 1;
    }
}

struct Encoder {
    std::vector<std::byte> bytes;

    template <class... Values> void operator()(const Values&... values) {
        (encode(values), ...);
    }

    template <class Type> void encode(const Type& value) {
        if constexpr (plainNumber<Type>) {
            if constexpr (std::is_same_v<Type, double>) {
                require(std::isfinite(value), "Cannot save nonfinite checkpoint number");
            }
            const auto offset = bytes.size();
            bytes.resize(offset + sizeof(Type));
            std::memcpy(bytes.data() + offset, &value, sizeof(Type));
        } else if constexpr (std::is_enum_v<Type> || std::is_same_v<Type, bool>) {
            static_assert(maximumTag<Type>() <= std::numeric_limits<std::uint8_t>::max());
            require(static_cast<unsigned>(value) <= maximumTag<Type>(), "Invalid checkpoint tag");
            encode(static_cast<std::uint8_t>(value));
        } else {
            inventoryFields(*this, value);
        }
    }

    void encode(const std::string& value) {
        encode(value.size());
        const auto text = std::as_bytes(std::span(value));
        bytes.insert(bytes.end(), text.begin(), text.end());
    }

    template <class Type, std::size_t length> void encode(const std::array<Type, length>& values) {
        for (const auto& item : values) {
            encode(item);
        }
    }

    template <class Type> void encode(const std::vector<Type>& values) {
        encode(values.size());
        for (const auto& item : values) {
            encode(item);
        }
    }

    template <class Key, class Value> void encode(const std::map<Key, Value>& values) {
        encode(values.size());
        for (const auto& [key, item] : values) {
            (*this)(key, item);
        }
    }

    template <class First, class Second> void encode(const std::pair<First, Second>& pair) {
        (*this)(pair.first, pair.second);
    }

    template <class Type> void encode(const std::optional<Type>& value) {
        encode(value.has_value());
        if (value) {
            encode(*value);
        }
    }

    template <class First, class Second> void encode(const std::variant<First, Second>& value) {
        encode(value.index() == 1);
        std::visit(
            [&](const auto& item) {
                encode(item);
            },
            value);
    }
};

struct Decoder {
    std::span<const std::byte> remaining;

    template <class... Values> void operator()(Values&... values) {
        (decode(values), ...);
    }

    void finish() const {
        require(remaining.empty(), "Unexpected trailing checkpoint data");
    }

    template <class Type> void decode(Type& value) {
        if constexpr (plainNumber<Type>) {
            require(remaining.size() >= sizeof(Type), "Incomplete checkpoint record");
            std::memcpy(&value, remaining.data(), sizeof(Type));
            remaining = remaining.subspan(sizeof(Type));
            if constexpr (std::is_same_v<Type, double>) {
                require(std::isfinite(value), "Nonfinite checkpoint number");
            }
        } else if constexpr (std::is_enum_v<Type> || std::is_same_v<Type, bool>) {
            std::uint8_t code{};
            decode(code);
            require(code <= maximumTag<Type>(), "Invalid checkpoint tag");
            value = static_cast<Type>(code);
        } else {
            inventoryFields(*this, value);
        }
    }

    std::size_t count() {
        std::size_t length{};
        decode(length);
        require(length <= remaining.size(), "Invalid checkpoint count");
        return length;
    }

    void decode(std::string& value) {
        const auto size = count();
        value.assign(reinterpret_cast<const char*>(remaining.data()), size);
        remaining = remaining.subspan(size);
    }

    template <class Type> void decodeNumbers(std::span<Type> values) {
        static_assert(plainNumber<Type>);
        require(values.size_bytes() <= remaining.size(), "Incomplete checkpoint record");
        if (!values.empty()) {
            std::memcpy(values.data(), remaining.data(), values.size_bytes());
            remaining = remaining.subspan(values.size_bytes());
        }
        if constexpr (std::is_same_v<Type, double>) {
            for (double value : values) {
                require(std::isfinite(value), "Nonfinite checkpoint number");
            }
        }
    }

    template <class Type, std::size_t length> void decode(std::array<Type, length>& values) {
        if constexpr (plainNumber<Type>) {
            decodeNumbers<Type>(values);
        } else {
            for (auto& item : values) {
                decode(item);
            }
        }
    }

    template <class Type> void decode(std::vector<Type>& values) {
        const auto length = count();
        if constexpr (plainNumber<Type>) {
            require(length <= remaining.size() / sizeof(Type), "Incomplete checkpoint record");
            values.resize(length);
            return decodeNumbers<Type>(values);
        }
        values.clear();
        // Serialized records omit alignment padding. Reserve once even when the final
        // packed array would be slightly too short for its native representation.
        values.reserve(std::min(length, remaining.size() / (sizeof(Type) / 2 + 1) + 1));
        for (std::size_t index = 0; index < length; ++index) {
            decode(values.emplace_back());
        }
    }

    template <class Key, class Value> void decode(std::map<Key, Value>& values) {
        const auto length = count();
        values.clear();
        for (std::size_t index = 0; index < length; ++index) {
            Key key{};
            decode(key);
            auto [entry, inserted] = values.try_emplace(std::move(key));
            require(inserted, "Duplicate checkpoint key");
            decode(entry->second);
        }
    }

    template <class First, class Second> void decode(std::pair<First, Second>& pair) {
        (*this)(pair.first, pair.second);
    }

    template <class Type> void decode(std::optional<Type>& value) {
        bool present{};
        decode(present);
        value.reset();
        if (present) {
            decode(value.emplace());
        }
    }

    template <class First, class Second> void decode(std::variant<First, Second>& value) {
        bool second{};
        decode(second);
        if (second) {
            decode(value.template emplace<1>());
        } else {
            decode(value.template emplace<0>());
        }
    }
};
} // namespace derivean::world::archive
