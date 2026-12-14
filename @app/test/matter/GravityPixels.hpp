#pragma once
#include <SDL3/SDL_rect.h>
#include <SDL3/SDL_surface.h>

namespace derivean::application::test::gravity {
void checkArrow(SDL_Surface* pixels, SDL_Rect viewport, double originColumn, double originRow, double acrossPixels,
                double downPixels);
void checkOcclusion(SDL_Surface* pixels, SDL_Rect plain, SDL_Rect hidden);
} // namespace derivean::application::test::gravity
