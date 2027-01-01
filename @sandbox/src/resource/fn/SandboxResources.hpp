#pragma once

#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"

#include <string_view>

namespace derivean::sandbox {

[[nodiscard]] terrain::EmbeddedResourceView findEmbeddedSandboxResource(std::string_view resourcePath) noexcept;
[[nodiscard]] terrain::EmbeddedResourceBundleMetrics embeddedSandboxResourceBundleMetrics() noexcept;

} // namespace derivean::sandbox
