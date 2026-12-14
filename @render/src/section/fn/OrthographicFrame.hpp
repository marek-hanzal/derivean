#pragma once
#include "section/schema/OrthographicFrame.hpp"
#include "section/schema/OrthographicView.hpp"
#include <SDL3/SDL_rect.h>
#include <expected>
#include <string>

namespace derivean::render {
[[nodiscard]] std::expected<OrthographicFrame, std::string> orthographicFrame(const OrthographicView& view,
                                                                              SDL_Rect viewport);
} // namespace derivean::render
