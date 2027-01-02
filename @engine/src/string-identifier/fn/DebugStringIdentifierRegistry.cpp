#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"

#include "string-identifier/service/StringIdentifierDebugRegistry.hpp"

#include <format>

namespace derivean::engine::stringIdentifier {

std::string formatStringIdentifierHexadecimal(StringIdentifier identifier) {
    return std::format("0x{:016X}", identifier.value);
}

#if DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY

namespace {

[[nodiscard]] StringIdentifierDebugRegistry& sharedDebugStringIdentifierRegistry() noexcept {
    static StringIdentifierDebugRegistry registry;
    return registry;
}

} // namespace

StringIdentifierRegistrationOutcome registerDebugStringIdentifier(StringIdentifier identifier,
                                                                  std::string_view debugLabel) noexcept {
    try {
        return sharedDebugStringIdentifierRegistry().registerExplicitSymbol(identifier, debugLabel);
    } catch (...) {
        return StringIdentifierRegistrationOutcome::EmptyIgnored;
    }
}

StringIdentifier registerDebugStringIdentifier(CompileTimeStringIdentifier symbol) noexcept {
    static_cast<void>(registerDebugStringIdentifier(symbol.identifier, symbol.debugTextView()));
    return symbol.identifier;
}

std::optional<std::string> resolveDebugStringIdentifier(StringIdentifier identifier) {
    return sharedDebugStringIdentifierRegistry().resolveSymbol(identifier);
}

std::string formatDebugStringIdentifier(StringIdentifier identifier) {
    if (const auto resolved = resolveDebugStringIdentifier(identifier); resolved.has_value()) {
        return *resolved;
    }
    return formatStringIdentifierHexadecimal(identifier);
}

std::size_t debugStringIdentifierRegistryEntryCount() noexcept {
    return sharedDebugStringIdentifierRegistry().registeredCount();
}

void clearDebugStringIdentifierRegistry() noexcept {
    sharedDebugStringIdentifierRegistry().clear();
}

#endif

} // namespace derivean::engine::stringIdentifier
