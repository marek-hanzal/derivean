#pragma once

#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"

#include <string_view>

namespace derivean::catalog {

[[nodiscard]] render::EmbeddedResourceView findEmbeddedCatalogResource(std::string_view resourcePath) noexcept;
[[nodiscard]] render::EmbeddedResourceBundleMetrics embeddedCatalogResourceBundleMetrics() noexcept;

} // namespace derivean::catalog
