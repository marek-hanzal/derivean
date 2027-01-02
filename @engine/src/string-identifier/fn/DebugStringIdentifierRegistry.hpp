#pragma once

#include "string-identifier/constant/StringIdentifierConstants.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifierRegistrationOutcome.hpp"

#include <cstddef>
#include <optional>
#include <string>
#include <string_view>

namespace derivean::engine::stringIdentifier {

[[nodiscard]] constexpr bool isDebugStringIdentifierRegistryEnabled() noexcept {
    return stringIdentifierDebugRegistryCompileTimeEnabled;
}

[[nodiscard]] std::string formatStringIdentifierHexadecimal(StringIdentifier identifier);

#if DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY

StringIdentifierRegistrationOutcome registerDebugStringIdentifier(StringIdentifier identifier,
                                                                  std::string_view debugLabel) noexcept;

StringIdentifier registerDebugStringIdentifier(CompileTimeStringIdentifier symbol) noexcept;

[[nodiscard]] std::optional<std::string> resolveDebugStringIdentifier(StringIdentifier identifier);

[[nodiscard]] std::string formatDebugStringIdentifier(StringIdentifier identifier);

[[nodiscard]] std::size_t debugStringIdentifierRegistryEntryCount() noexcept;

void clearDebugStringIdentifierRegistry() noexcept;

#else

inline StringIdentifierRegistrationOutcome registerDebugStringIdentifier(StringIdentifier /*identifier*/,
                                                                         std::string_view /*debugLabel*/) noexcept {
    return StringIdentifierRegistrationOutcome::EmptyIgnored;
}

inline StringIdentifier registerDebugStringIdentifier(CompileTimeStringIdentifier symbol) noexcept {
    return symbol.identifier;
}

[[nodiscard]] inline std::optional<std::string> resolveDebugStringIdentifier(StringIdentifier /*identifier*/) {
    return std::nullopt;
}

[[nodiscard]] inline std::string formatDebugStringIdentifier(StringIdentifier identifier) {
    return formatStringIdentifierHexadecimal(identifier);
}

[[nodiscard]] inline std::size_t debugStringIdentifierRegistryEntryCount() noexcept {
    return 0U;
}

inline void clearDebugStringIdentifierRegistry() noexcept {
}

#endif

} // namespace derivean::engine::stringIdentifier
