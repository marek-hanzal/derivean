#pragma once

#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"

#include <format>
#include <string>
#include <string_view>

namespace derivean::catalog {

[[nodiscard]] render::EmbeddedResourceView findEmbeddedCatalogResource(std::string_view resourcePath) noexcept;
[[nodiscard]] render::EmbeddedResourceBundleMetrics embeddedCatalogResourceBundleMetrics() noexcept;

[[nodiscard]] inline render::EmbeddedResourceView requireEmbeddedCatalogResource(std::string_view resourcePath,
                                                                                 std::string& errorMessageOut) {
    const render::EmbeddedResourceView resourceView = findEmbeddedCatalogResource(resourcePath);
    if (resourceView.isEmpty()) {
        errorMessageOut = std::format("Missing embedded catalog resource: {}", resourcePath);
    }
    return resourceView;
}

} // namespace derivean::catalog
