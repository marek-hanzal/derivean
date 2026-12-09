#pragma once

#include "preview-window/schema/PreviewWindow.hpp"

namespace derivean::application {

[[nodiscard]] const PreviewWindow& selectPreview(std::string_view argument) noexcept;

} // namespace derivean::application
