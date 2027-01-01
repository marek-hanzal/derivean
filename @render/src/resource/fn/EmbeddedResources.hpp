#pragma once

#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"

#include <string_view>

namespace derivean::render {

[[nodiscard]] terrain::EmbeddedResourceView findEmbeddedRenderResource(std::string_view resourcePath) noexcept;
[[nodiscard]] terrain::EmbeddedResourceBundleMetrics embeddedRenderResourceBundleMetrics() noexcept;

} // namespace derivean::render
