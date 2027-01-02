#pragma once

#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <string_view>

namespace derivean::terrain {

[[nodiscard]] EmbeddedResourceView findEmbeddedTerrainResource(std::string_view resourcePath) noexcept;
[[nodiscard]] EmbeddedResourceView findEmbeddedTerrainResourceByIdentifier(
    engine::stringIdentifier::StringIdentifier resourceIdentifier) noexcept;
[[nodiscard]] EmbeddedResourceBundleMetrics embeddedTerrainResourceBundleMetrics() noexcept;

} // namespace derivean::terrain
