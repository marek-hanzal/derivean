#pragma once

#include "resource/schema/ApplicationResourceView.hpp"
#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"

#include <string_view>

namespace derivean::application {

[[nodiscard]] ApplicationResourceView findApplicationResource(std::string_view resourcePath) noexcept;
[[nodiscard]] terrain::EmbeddedResourceBundleMetrics applicationResourceBundleMetrics() noexcept;

} // namespace derivean::application
