#include "GravityPixels.hpp"
#include "GravityReport.hpp"
#include "calculation-acceptance/Expect.hpp"
#include <cstdio>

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

void checkBodies(SDL_Surface* pixels, std::size_t index) {
    for (const int offset : {-pixelsPerHalfSeparation, pixelsPerHalfSeparation}) {
        const int centerColumn = surfaceLeft + viewportWidth / 2;
        const int centerRow = rowTop(index) + viewportHeight / 2;
        // Project both possible center lines. Only one should contain hot iron in each revision.
        const auto alongX = readPixel(pixels, centerColumn + 4 * offset / 5, centerRow + 12 * offset / 25);
        const auto alongY = readPixel(pixels, centerColumn + 3 * offset / 5, centerRow - 16 * offset / 25);
        const auto& iron = index == 0 ? alongX : alongY;
        const auto& vacuum = index == 0 ? alongY : alongX;
        require(iron[0] > iron[1] && iron[1] > iron[2] && vacuum == std::array<Uint8, 4>{12, 16, 21, 255},
                std::format("unexpected 3D iron coverage at offset {} pixels in row {}", offset, index));
    }
}
} // namespace

void checkOcclusion(SDL_Surface* pixels, SDL_Rect plain, SDL_Rect hidden) {
    for (int row = 0; row < plain.h; ++row) {
        for (int column = 0; column < plain.w; ++column) {
            if (readPixel(pixels, plain.x + column, plain.y + row) !=
                readPixel(pixels, hidden.x + column, hidden.y + row)) {
                throw std::runtime_error(std::format("probe behind iron visible at ({},{})", column, row));
            }
        }
    }
    std::printf("S05 occlusion | %d identical pixels with and without a probe behind iron\n", plain.w * plain.h);
}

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

void checkGravityPixels(SDL_Surface* pixels, const std::array<Panel, 2>& panels, double separationHalfMeters,
                        double arrowScaleSecondsSquared) {
    const double scale = pixelsPerHalfSeparation / separationHalfMeters;
    const double vectorScale = scale * arrowScaleSecondsSquared;
    for (std::size_t index = 0; index < panels.size(); ++index) {
        checkBodies(pixels, index);
        const auto& probe = panels[index].probe;
        const auto& [positionX, positionY, positionZ] = probe.positionMeters;
        const auto& [accelerationX, accelerationY, accelerationZ] = probe.sample.accelerationMetersPerSecondSquared;
        // For camera (9,-12,20), Z up: right = (4,3,0)/5 and up = (-12,16,15)/25.
        checkArrow(pixels, {surfaceLeft, rowTop(index), viewportWidth, viewportHeight},
                   viewportWidth * 0.5 + scale * (4 * positionX + 3 * positionY) / 5,
                   viewportHeight * 0.5 - scale * (-12 * positionX + 16 * positionY + 15 * positionZ) / 25,
                   vectorScale * (4 * accelerationX + 3 * accelerationY) / 5,
                   -vectorScale * (-12 * accelerationX + 16 * accelerationY + 15 * accelerationZ) / 25);
        checkArrow(pixels, {sectionLeft, rowTop(index), viewportWidth, viewportHeight},
                   viewportWidth * 0.5 + scale * positionX, viewportHeight * 0.5 - scale * positionY,
                   vectorScale * accelerationX, -vectorScale * accelerationY);
    }
}
} // namespace derivean::application::test::gravity
