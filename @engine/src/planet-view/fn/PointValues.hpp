#pragma once
#include "planet-view/schema/Layer.hpp"
#include "planet-view/schema/Source.hpp"
#include <expected>
#include <string>

namespace derivean::engine::planetView {
[[nodiscard]] std::expected<void, std::string> validateSource(const Source& source);

[[nodiscard]] double pointValue(const Source& source, std::size_t point, Layer layer);
} // namespace derivean::engine::planetView
