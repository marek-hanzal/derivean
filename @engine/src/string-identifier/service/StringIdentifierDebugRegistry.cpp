#include "string-identifier/service/StringIdentifierDebugRegistry.hpp"

#include "string-identifier/fn/StringIdentifierOperations.hpp"

#include <mutex>

namespace derivean::engine::stringIdentifier {

StringIdentifierRegistrationOutcome StringIdentifierDebugRegistry::registerSymbol(std::string_view sourceText,
                                                                                  StringIdentifier* identifierOut) {
    const StringIdentifier identifier = hashStringIdentifier(sourceText);
    if (identifierOut != nullptr) {
        *identifierOut = identifier;
    }
    return registerExplicitSymbol(identifier, sourceText);
}

StringIdentifierRegistrationOutcome StringIdentifierDebugRegistry::registerExplicitSymbol(StringIdentifier identifier,
                                                                                          std::string_view debugLabel) {
    if (identifier.isEmpty() || debugLabel.empty()) {
        return StringIdentifierRegistrationOutcome::EmptyIgnored;
    }

    {
        const std::shared_lock readLock(registryMutex_);
        const auto existing = labelsByIdentifier_.find(identifier);
        if (existing != labelsByIdentifier_.end()) {
            return existing->second == debugLabel ? StringIdentifierRegistrationOutcome::AlreadyRegistered
                                                  : StringIdentifierRegistrationOutcome::CollisionDetected;
        }
    }

    const std::unique_lock writeLock(registryMutex_);
    const auto [iterator, inserted] = labelsByIdentifier_.try_emplace(identifier, debugLabel);
    if (inserted) {
        return StringIdentifierRegistrationOutcome::Inserted;
    }
    return iterator->second == debugLabel ? StringIdentifierRegistrationOutcome::AlreadyRegistered
                                          : StringIdentifierRegistrationOutcome::CollisionDetected;
}

std::optional<std::string> StringIdentifierDebugRegistry::resolveSymbol(StringIdentifier identifier) const {
    if (identifier.isEmpty()) {
        return std::nullopt;
    }
    const std::shared_lock readLock(registryMutex_);
    const auto existing = labelsByIdentifier_.find(identifier);
    if (existing == labelsByIdentifier_.end()) {
        return std::nullopt;
    }
    return existing->second;
}

std::size_t StringIdentifierDebugRegistry::registeredCount() const noexcept {
    const std::shared_lock readLock(registryMutex_);
    return labelsByIdentifier_.size();
}

void StringIdentifierDebugRegistry::clear() noexcept {
    const std::unique_lock writeLock(registryMutex_);
    labelsByIdentifier_.clear();
}

} // namespace derivean::engine::stringIdentifier
