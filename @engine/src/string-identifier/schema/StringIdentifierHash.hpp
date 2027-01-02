#pragma once

#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <cstddef>
#include <functional>

namespace derivean::engine::stringIdentifier {

// Avalanche hash functor for std::unordered_map / std::unordered_set keyed by StringIdentifier.
struct StringIdentifierHash {
    using is_transparent = void;

    [[nodiscard]] constexpr std::size_t operator()(StringIdentifier identifier) const noexcept {
        return static_cast<std::size_t>(mixStringIdentifierBucketHash(identifier.value));
    }
};

} // namespace derivean::engine::stringIdentifier

template <> struct std::hash<derivean::engine::stringIdentifier::StringIdentifier> {
    [[nodiscard]] constexpr std::size_t operator()(
        derivean::engine::stringIdentifier::StringIdentifier identifier) const noexcept {
        return derivean::engine::stringIdentifier::StringIdentifierHash{}(identifier);
    }
};
