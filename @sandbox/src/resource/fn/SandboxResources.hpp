#pragma once

#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"

#include <string_view>

namespace derivean::sandbox {

[[nodiscard]] render::EmbeddedResourceView findEmbeddedSandboxResource(std::string_view resourcePath) noexcept;
[[nodiscard]] render::EmbeddedResourceBundleMetrics embeddedSandboxResourceBundleMetrics() noexcept;

} // namespace derivean::sandbox
