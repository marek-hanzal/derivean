#pragma once

#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"

#include <string_view>

namespace derivean::terrain {

[[nodiscard]] EmbeddedResourceView findEmbeddedTerrainResource(std::string_view resourcePath) noexcept;
[[nodiscard]] EmbeddedResourceBundleMetrics embeddedTerrainResourceBundleMetrics() noexcept;

} // namespace derivean::terrain
