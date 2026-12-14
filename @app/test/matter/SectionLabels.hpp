#pragma once
#include <string>

namespace derivean::application::test::labels {
[[nodiscard]] std::string startDocument();
void text(std::string& document, int left, int top, const char* style, const std::string& value);
void strip(std::string& document, int left, int top, int width, int height, const char* color);
} // namespace derivean::application::test::labels
