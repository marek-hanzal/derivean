#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"

#include "string-identifier/service/StringIdentifierDebugRegistry.hpp"

#include <cstdio>
#include <format>

namespace derivean::engine::stringIdentifier {

std::string formatStringIdentifierHexadecimal(StringIdentifier identifier) {
    return std::format("0x{:016X}", identifier.value);
}

#if DERIVEAN_ENABLE_STRING_IDENTIFIER_DEBUG_REGISTRY

namespace {

[[nodiscard]] StringIdentifierDebugRegistry& sharedDebugStringIdentifierRegistry() {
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
    const std::string_view debugText = symbol.debugTextView();
    const StringIdentifierRegistrationOutcome outcome = registerDebugStringIdentifier(symbol.identifier, debugText);
    if (outcome == StringIdentifierRegistrationOutcome::CollisionDetected) {
        std::fprintf(stderr, "[string-identifier] Hash collision detected for 0x%016llX ('%.*s')\n",
                     static_cast<unsigned long long>(symbol.identifier.value), static_cast<int>(debugText.size()),
                     debugText.data());
    }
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
    try {
        return sharedDebugStringIdentifierRegistry().registeredCount();
    } catch (...) {
        return 0U;
    }
}

void clearDebugStringIdentifierRegistry() noexcept {
    try {
        sharedDebugStringIdentifierRegistry().clear();
    } catch (...) {
    }
}

#endif

} // namespace derivean::engine::stringIdentifier
