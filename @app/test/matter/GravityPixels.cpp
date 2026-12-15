#include "GravityPixels.hpp"
#include "calculation-acceptance/Expect.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <format>
#include <stdexcept>

namespace derivean::application::test::gravity {
namespace {
using engine::test::compare;
using engine::test::require;

std::array<Uint8, 4> readPixel(SDL_Surface* pixels, int column, int row) {
    std::array<Uint8, 4> channels{};
    auto& [red, green, blue, alpha] = channels;
    if (!SDL_ReadSurfacePixel(pixels, column, row, &red, &green, &blue, &alpha)) {
        throw std::runtime_error(std::format("pixel ({},{}): {}", column, row, SDL_GetError()));
    }
    return channels;
}
} // namespace

// Recover the direction from the downloaded image, independently of vertex order and camera implementation.
void checkArrow(SDL_Surface* pixels, SDL_Rect viewport, double originColumn, double originRow, double acrossPixels,
                double downPixels) {
    const auto label = std::format("viewport ({},{})", viewport.x, viewport.y);
    const double length = std::hypot(acrossPixels, downPixels);
    double markerColumns = 0;
    double markerRows = 0;
    int markerPixels = 0;
    int arrowPixels = 0;
    double tip = 0;
    double transverseSum = 0;
    double widestHead = 0;
    double widestStem = 0;
    for (int row = 0; row < viewport.h; ++row) {
        for (int column = 0; column < viewport.w; ++column) {
            const auto [red, green, blue, alpha] = readPixel(pixels, viewport.x + column, viewport.y + row);
            if (red >= 254 && green >= 254 && blue >= 254) {
                ++markerPixels;
                markerColumns += column + 0.5;
                markerRows += row + 0.5;
            }
            if (std::abs(red - 118) > 1 || std::abs(green - 221) > 1 || std::abs(blue - 203) > 1) {
                continue;
            }
            require(length > 0, "zero gravity drew an arrow");
            const double across = column + 0.5 - originColumn;
            const double down = row + 0.5 - originRow;
            const double along = (across * acrossPixels + down * downPixels) / length;
            const double transverse = (down * acrossPixels - across * downPixels) / length;
            if (!(along > 0 && along <= length + 0.5)) {
                throw std::runtime_error(std::format("{} arrow pixel ({},{}) projects {:.3f} outside [0,{:.3f}] pixels",
                                                     label, column, row, along, length));
            }
            ++arrowPixels;
            tip = std::max(tip, along);
            transverseSum += transverse;
            auto& width = along < length * 0.5 ? widestStem : widestHead;
            width = std::max(width, std::abs(transverse));
        }
    }
    // A six-pixel-radius marker may lose its overlapping forward half-shaft in the depth test.
    require(markerPixels >= 75 && markerPixels <= 125, std::format("{} marker area {} pixels", label, markerPixels));
    compare(markerColumns / markerPixels, originColumn, label + " probe column, pixels", 1.25);
    compare(markerRows / markerPixels, originRow, label + " probe row, pixels", 1.25);
    if (length == 0) {
        return;
    }
    require(arrowPixels > 100 && widestHead > 6 && widestStem > 2 && widestStem < 4,
            std::format("{} arrow area {} pixels, stem/head half widths {:.3f}/{:.3f} pixels", label, arrowPixels,
                        widestStem, widestHead));
    compare(tip, length, label + " arrow tip, pixels", 2);
    compare(transverseSum / arrowPixels, 0, label + " transverse centroid, pixels", 0.5);
    std::puts(
        std::format("S05 {} | predicted delta ({:.4f}, {:.4f}) px, GPU tip {:.4f}/{:.4f} px, transverse {:.4f} px",
                    label, acrossPixels, downPixels, tip, length, transverseSum / arrowPixels)
            .c_str());
}
} // namespace derivean::application::test::gravity
