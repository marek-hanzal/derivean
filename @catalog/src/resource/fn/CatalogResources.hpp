#pragma once

#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"
#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <format>
#include <string>
#include <string_view>

namespace derivean::catalog {

[[nodiscard]] terrain::EmbeddedResourceView findEmbeddedCatalogResource(std::string_view resourcePath) noexcept;
[[nodiscard]] terrain::EmbeddedResourceView findEmbeddedCatalogResourceByIdentifier(
    engine::stringIdentifier::StringIdentifier resourceIdentifier) noexcept;
[[nodiscard]] terrain::EmbeddedResourceBundleMetrics embeddedCatalogResourceBundleMetrics() noexcept;

[[nodiscard]] inline terrain::EmbeddedResourceView requireEmbeddedCatalogResource(
    engine::stringIdentifier::CompileTimeStringIdentifier resourceIdentifier, std::string& errorMessageOut) {
    static_cast<void>(engine::stringIdentifier::registerDebugStringIdentifier(resourceIdentifier));
    const terrain::EmbeddedResourceView resourceView =
        findEmbeddedCatalogResourceByIdentifier(resourceIdentifier.identifier);
    if (resourceView.isEmpty()) {
        const std::string_view debugPath = resourceIdentifier.debugTextView();
        errorMessageOut =
            !debugPath.empty()
                ? std::format("Missing embedded catalog resource: {}", debugPath)
                : std::format("Missing embedded catalog resource: {}",
                              engine::stringIdentifier::formatDebugStringIdentifier(resourceIdentifier.identifier));
    }
    return resourceView;
}

} // namespace derivean::catalog
