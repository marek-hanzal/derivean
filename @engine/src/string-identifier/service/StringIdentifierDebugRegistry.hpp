#pragma once

#include "string-identifier/schema/StringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifierHash.hpp"
#include "string-identifier/schema/StringIdentifierRegistrationOutcome.hpp"

#include <cstddef>
#include <optional>
#include <shared_mutex>
#include <string>
#include <string_view>
#include <unordered_map>

namespace derivean::engine::stringIdentifier {

// Thread-safe reverse-lookup registry mapping 64-bit StringIdentifier values back to diagnostic labels
// with collision detection. Instantiated globally only in dev/inspector builds (#768); also instantiable
// locally in unit tests across all build configurations.
class StringIdentifierDebugRegistry {
  public:
    StringIdentifierDebugRegistry() = default;
    ~StringIdentifierDebugRegistry() = default;

    StringIdentifierDebugRegistry(const StringIdentifierDebugRegistry&) = delete;
    StringIdentifierDebugRegistry& operator=(const StringIdentifierDebugRegistry&) = delete;

    StringIdentifierRegistrationOutcome registerSymbol(std::string_view sourceText,
                                                       StringIdentifier* identifierOut = nullptr);

    StringIdentifierRegistrationOutcome registerExplicitSymbol(StringIdentifier identifier,
                                                               std::string_view debugLabel);

    [[nodiscard]] std::optional<std::string> resolveSymbol(StringIdentifier identifier) const;
    [[nodiscard]] std::size_t registeredCount() const noexcept;
    void clear() noexcept;

  private:
    mutable std::shared_mutex registryMutex_;
    std::unordered_map<StringIdentifier, std::string, StringIdentifierHash> labelsByIdentifier_;
};

} // namespace derivean::engine::stringIdentifier
