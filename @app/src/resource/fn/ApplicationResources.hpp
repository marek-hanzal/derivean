#pragma once

#include "resource/schema/ApplicationResourceView.hpp"
#include "resource/schema/EmbeddedResourceBundleMetrics.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <string_view>

namespace derivean::application {

[[nodiscard]] ApplicationResourceView findApplicationResource(std::string_view resourcePath) noexcept;
[[nodiscard]] ApplicationResourceView findApplicationResourceByIdentifier(
    engine::stringIdentifier::StringIdentifier resourceIdentifier) noexcept;
[[nodiscard]] terrain::EmbeddedResourceBundleMetrics applicationResourceBundleMetrics() noexcept;

} // namespace derivean::application
