#pragma once

#include "opaque/schema/OpaqueSurface.hpp"
#include "section/fn/ProjectSection.hpp"
#include <functional>

namespace derivean::application::test {
struct SectionImage {
    std::string labels;
    std::vector<SDL_Vertex> triangles;

    // Interior samples are independent of the projection. Allow one channel step for UNORM conversion.
    struct Witness {
        int column;
        int row;
        int red;
        int green;
        int blue;
    };

    std::vector<Witness> witnesses;
    std::vector<render::OpaqueSurface> surfaces;
    std::function<void(SDL_Surface*)> verifyPixels;
};

void appendSection(SectionImage& image, const world::SectionReading& reading, SDL_FRect viewport,
                   std::span<const SDL_FColor> colors);
[[nodiscard]] bool saveSectionImage(const SectionImage& image, const char* destination);
} // namespace derivean::application::test
