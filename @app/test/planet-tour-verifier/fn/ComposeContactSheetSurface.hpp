#pragma once

#include "planet-tour-verifier/constant/BitmapGlyphFont.hpp"
#include "planet-tour-verifier/constant/PlanetTourConstants.hpp"
#include "planet-tour-verifier/schema/PlanetTourVerificationReport.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <format>
#include <memory>
#include <span>
#include <string>
#include <string_view>

namespace derivean::application::planetTour {

struct ContactSheetColor {
    std::uint8_t red = 0U;
    std::uint8_t green = 0U;
    std::uint8_t blue = 0U;
};

namespace detail {

inline void fillSurfaceRectangleRgb24(SDL_Surface& surface, std::uint32_t originX, std::uint32_t originY,
                                      std::uint32_t widthPixels, std::uint32_t heightPixels,
                                      ContactSheetColor color) noexcept {
    if (surface.pixels == nullptr || surface.w <= 0 || surface.h <= 0) {
        return;
    }
    const auto surfaceWidth = static_cast<std::uint32_t>(surface.w);
    const auto surfaceHeight = static_cast<std::uint32_t>(surface.h);
    const std::uint32_t endX = std::min(originX + widthPixels, surfaceWidth);
    const std::uint32_t endY = std::min(originY + heightPixels, surfaceHeight);
    auto* const baseBytes = static_cast<std::uint8_t*>(surface.pixels);
    for (std::uint32_t rowIndex = originY; rowIndex < endY; ++rowIndex) {
        std::uint8_t* const rowPointer = baseBytes + static_cast<std::size_t>(rowIndex) * surface.pitch;
        for (std::uint32_t columnIndex = originX; columnIndex < endX; ++columnIndex) {
            std::uint8_t* const pixel = rowPointer + static_cast<std::size_t>(columnIndex) * 3U;
            pixel[0] = color.red;
            pixel[1] = color.green;
            pixel[2] = color.blue;
        }
    }
}

inline void drawBitmapTextRgb24(SDL_Surface& surface, std::uint32_t originX, std::uint32_t originY,
                                std::uint32_t maximumRightX, std::string_view text, std::uint32_t scale,
                                ContactSheetColor color) noexcept {
    const std::uint32_t safeScale = std::max(scale, 1U);
    const std::uint32_t scaledGlyphWidth = bitmapGlyphWidthPixels * safeScale;
    std::uint32_t cursorX = originX;
    for (const char character : text) {
        if (cursorX + scaledGlyphWidth > maximumRightX) {
            break;
        }
        const BitmapGlyphRows glyph = lookupBitmapGlyphRows(character);
        for (std::uint32_t glyphRow = 0U; glyphRow < bitmapGlyphHeightPixels; ++glyphRow) {
            const std::uint8_t rowMask = glyph.rows[glyphRow];
            for (std::uint32_t glyphColumn = 0U; glyphColumn < bitmapGlyphWidthPixels; ++glyphColumn) {
                if ((rowMask & (1U << (bitmapGlyphWidthPixels - 1U - glyphColumn))) != 0U) {
                    fillSurfaceRectangleRgb24(surface, cursorX + glyphColumn * safeScale,
                                              originY + glyphRow * safeScale, safeScale, safeScale, color);
                }
            }
        }
        cursorX += bitmapGlyphAdvancePixels * safeScale;
    }
}

inline void blitTileSurfaceRgb24(SDL_Surface& destination, std::uint32_t destinationX, std::uint32_t destinationY,
                                 const SDL_Surface& sourceTile, std::uint32_t targetWidthPixels,
                                 std::uint32_t targetHeightPixels) noexcept {
    if (destination.pixels == nullptr || sourceTile.pixels == nullptr || sourceTile.format != SDL_PIXELFORMAT_RGB24 ||
        sourceTile.w <= 0 || sourceTile.h <= 0) {
        return;
    }
    const auto sourceWidth = static_cast<std::uint32_t>(sourceTile.w);
    const auto sourceHeight = static_cast<std::uint32_t>(sourceTile.h);
    const auto* const sourceBytes = static_cast<const std::uint8_t*>(sourceTile.pixels);
    auto* const destinationBytes = static_cast<std::uint8_t*>(destination.pixels);

    if (sourceWidth == targetWidthPixels && sourceHeight == targetHeightPixels) {
        const std::size_t rowByteCount = static_cast<std::size_t>(targetWidthPixels) * 3U;
        for (std::uint32_t rowIndex = 0U; rowIndex < targetHeightPixels; ++rowIndex) {
            const std::uint8_t* const sourceRow = sourceBytes + static_cast<std::size_t>(rowIndex) * sourceTile.pitch;
            std::uint8_t* const destinationRow = destinationBytes +
                                                 static_cast<std::size_t>(destinationY + rowIndex) * destination.pitch +
                                                 static_cast<std::size_t>(destinationX) * 3U;
            std::memcpy(destinationRow, sourceRow, rowByteCount);
        }
        return;
    }

    for (std::uint32_t rowIndex = 0U; rowIndex < targetHeightPixels; ++rowIndex) {
        const std::uint32_t sourceRowIndex = (rowIndex * sourceHeight) / targetHeightPixels;
        const std::uint8_t* const sourceRow = sourceBytes + static_cast<std::size_t>(sourceRowIndex) * sourceTile.pitch;
        std::uint8_t* const destinationRow = destinationBytes +
                                             static_cast<std::size_t>(destinationY + rowIndex) * destination.pitch +
                                             static_cast<std::size_t>(destinationX) * 3U;
        for (std::uint32_t columnIndex = 0U; columnIndex < targetWidthPixels; ++columnIndex) {
            const std::uint32_t sourceColumnIndex = (columnIndex * sourceWidth) / targetWidthPixels;
            const std::uint8_t* const sourcePixel = sourceRow + static_cast<std::size_t>(sourceColumnIndex) * 3U;
            std::uint8_t* const destinationPixel = destinationRow + static_cast<std::size_t>(columnIndex) * 3U;
            destinationPixel[0] = sourcePixel[0];
            destinationPixel[1] = sourcePixel[1];
            destinationPixel[2] = sourcePixel[2];
        }
    }
}

} // namespace detail

using OwnedRgb24Surface = std::unique_ptr<SDL_Surface, decltype(&SDL_DestroySurface)>;

[[nodiscard]] inline OwnedRgb24Surface composePlanetTourContactSheet(const PlanetTourVerificationReport& report,
                                                                     std::span<const SDL_Surface* const> tileSurfaces,
                                                                     std::uint32_t tileWidthPixels,
                                                                     std::uint32_t tileHeightPixels) {
    OwnedRgb24Surface contactSheet(nullptr, SDL_DestroySurface);
    if (tileWidthPixels == 0U || tileHeightPixels == 0U) {
        return contactSheet;
    }

    const std::uint32_t cellWidthPixels = tileWidthPixels + 2U * contactSheetTileBorderPixels;
    const std::uint32_t cellHeightPixels =
        tileHeightPixels + contactSheetTileCaptionHeightPixels + 2U * contactSheetTileBorderPixels;
    const std::uint32_t totalWidthPixels = 2U * contactSheetOuterMarginPixels +
                                           planetTourGridColumnCount * cellWidthPixels +
                                           (planetTourGridColumnCount - 1U) * contactSheetTileGapPixels;
    const std::uint32_t totalHeightPixels = 2U * contactSheetOuterMarginPixels + contactSheetHeaderBannerHeightPixels +
                                            contactSheetTileGapPixels + planetTourGridRowCount * cellHeightPixels +
                                            (planetTourGridRowCount - 1U) * contactSheetTileGapPixels;

    contactSheet.reset(SDL_CreateSurface(static_cast<int>(totalWidthPixels), static_cast<int>(totalHeightPixels),
                                         SDL_PIXELFORMAT_RGB24));
    if (!contactSheet) {
        return contactSheet;
    }

    constexpr ContactSheetColor canvasBackground{11U, 15U, 22U};
    constexpr ContactSheetColor headerBackground{19U, 26U, 37U};
    constexpr ContactSheetColor captionBackground{17U, 22U, 32U};
    constexpr ContactSheetColor missingTileFill{38U, 22U, 26U};
    constexpr ContactSheetColor primaryTextColor{236U, 242U, 250U};
    constexpr ContactSheetColor secondaryTextColor{164U, 178U, 198U};
    constexpr ContactSheetColor passAccentColor{46U, 184U, 114U};
    constexpr ContactSheetColor failAccentColor{224U, 72U, 72U};

    detail::fillSurfaceRectangleRgb24(*contactSheet, 0U, 0U, totalWidthPixels, totalHeightPixels, canvasBackground);

    // Top global verification status banner.
    const std::uint32_t bannerWidthPixels = totalWidthPixels - 2U * contactSheetOuterMarginPixels;
    detail::fillSurfaceRectangleRgb24(*contactSheet, contactSheetOuterMarginPixels, contactSheetOuterMarginPixels,
                                      bannerWidthPixels, contactSheetHeaderBannerHeightPixels, headerBackground);
    const ContactSheetColor globalAccent = report.passed ? passAccentColor : failAccentColor;
    detail::fillSurfaceRectangleRgb24(*contactSheet, contactSheetOuterMarginPixels, contactSheetOuterMarginPixels, 8U,
                                      contactSheetHeaderBannerHeightPixels, globalAccent);

    const std::string headlineText = std::format(
        "DERIVEAN PLANET TOUR VERIFIER  |  SEED {}  |  REV {}  |  {}/{}  |  VAL:{}", report.configuration.planetSeed,
        report.gitRevision, report.platformKey, report.gpuDriverName, report.gpuValidationEnabled ? "ON" : "OFF");
    const std::string summaryText = std::format(
        "HDR NAN:{}  INF:{}  |  GPU VALIDATION ERRORS:{}  |  JOLT FALL-THROUGH:{}  |  WALL:{:.1f}S  |  STATUS:{}",
        report.totalHighDynamicRangeNotANumberPixels, report.totalHighDynamicRangeInfinityPixels,
        report.totalGpuValidationErrorCount, report.totalJoltFallThroughCount, report.totalWallMilliseconds / 1000.0,
        report.passed ? "PASS" : "FAIL");
    const std::uint32_t bannerRightX = contactSheetOuterMarginPixels + bannerWidthPixels - 12U;
    detail::drawBitmapTextRgb24(*contactSheet, contactSheetOuterMarginPixels + 22U, contactSheetOuterMarginPixels + 10U,
                                bannerRightX, headlineText, 2U, primaryTextColor);
    detail::drawBitmapTextRgb24(*contactSheet, contactSheetOuterMarginPixels + 22U, contactSheetOuterMarginPixels + 34U,
                                bannerRightX, summaryText, 2U, globalAccent);

    // Render all 10 tiles in a clean 5x2 grid with per-stop captions and pass/fail borders.
    const std::uint32_t gridOriginY =
        contactSheetOuterMarginPixels + contactSheetHeaderBannerHeightPixels + contactSheetTileGapPixels;
    for (std::size_t stopIndex = 0U; stopIndex < planetTourStopCount; ++stopIndex) {
        const std::uint32_t columnIndex = static_cast<std::uint32_t>(stopIndex % planetTourGridColumnCount);
        const std::uint32_t rowIndex = static_cast<std::uint32_t>(stopIndex / planetTourGridColumnCount);
        const std::uint32_t cellX =
            contactSheetOuterMarginPixels + columnIndex * (cellWidthPixels + contactSheetTileGapPixels);
        const std::uint32_t cellY = gridOriginY + rowIndex * (cellHeightPixels + contactSheetTileGapPixels);

        const bool hasStopReport = stopIndex < report.stopReports.size();
        const bool stopPassed = hasStopReport && report.stopReports[stopIndex].passed;
        const ContactSheetColor borderColor = stopPassed ? passAccentColor : failAccentColor;

        detail::fillSurfaceRectangleRgb24(*contactSheet, cellX, cellY, cellWidthPixels, cellHeightPixels, borderColor);
        const std::uint32_t imageX = cellX + contactSheetTileBorderPixels;
        const std::uint32_t imageY = cellY + contactSheetTileBorderPixels;
        if (stopIndex < tileSurfaces.size() && tileSurfaces[stopIndex] != nullptr) {
            detail::blitTileSurfaceRgb24(*contactSheet, imageX, imageY, *tileSurfaces[stopIndex], tileWidthPixels,
                                         tileHeightPixels);
        } else {
            detail::fillSurfaceRectangleRgb24(*contactSheet, imageX, imageY, tileWidthPixels, tileHeightPixels,
                                              missingTileFill);
        }

        const std::uint32_t captionY = imageY + tileHeightPixels;
        detail::fillSurfaceRectangleRgb24(*contactSheet, imageX, captionY, tileWidthPixels,
                                          contactSheetTileCaptionHeightPixels, captionBackground);

        if (hasStopReport) {
            const TourStopVerificationReport& stopReport = report.stopReports[stopIndex];
            const std::size_t stopNotANumber = stopReport.sceneHighDynamicRangeAudit.notANumberPixelCount +
                                               stopReport.temporalAntialiasingAudit.notANumberPixelCount +
                                               stopReport.bloomMipZeroAudit.notANumberPixelCount;
            const std::size_t stopInfinity = stopReport.sceneHighDynamicRangeAudit.infinityPixelCount +
                                             stopReport.temporalAntialiasingAudit.infinityPixelCount +
                                             stopReport.bloomMipZeroAudit.infinityPixelCount;
            const double displayElevationMeters =
                std::abs(stopReport.pose.groundElevationMeters) < 0.5 ? 0.0 : stopReport.pose.groundElevationMeters;
            const std::string telemetryLine = std::format(
                "LAT {:+.1f} LON {:+.1f} EL {:+.0f}M SUN {:+.0f}  HDR:{}/{} JOLT:{}", stopReport.pose.latitudeDegrees,
                stopReport.pose.longitudeDegrees, displayElevationMeters, stopReport.pose.solarElevationDegrees,
                stopNotANumber, stopInfinity, stopReport.joltProbe.passed() ? "OK" : "FAIL");
            const std::uint32_t captionRightX = imageX + tileWidthPixels - 6U;
            const std::uint32_t badgeWidthPixels = 64U;
            const std::uint32_t badgeHeightPixels = 18U;
            const bool showStatusBadge = tileWidthPixels > badgeWidthPixels + 24U;
            const std::uint32_t titleRightX =
                showStatusBadge ? (imageX + tileWidthPixels - badgeWidthPixels - 14U) : captionRightX;
            detail::drawBitmapTextRgb24(*contactSheet, imageX + 10U, captionY + 7U, titleRightX,
                                        stopReport.pose.displayTitle, 2U, primaryTextColor);
            if (showStatusBadge) {
                const std::uint32_t badgeX = imageX + tileWidthPixels - badgeWidthPixels - 8U;
                const std::uint32_t badgeY = captionY + 5U;
                detail::fillSurfaceRectangleRgb24(*contactSheet, badgeX, badgeY, badgeWidthPixels, badgeHeightPixels,
                                                  borderColor);
                detail::drawBitmapTextRgb24(*contactSheet, badgeX + 9U, badgeY + 2U, badgeX + badgeWidthPixels - 2U,
                                            stopPassed ? "PASS" : "FAIL", 2U, canvasBackground);
            }
            detail::drawBitmapTextRgb24(*contactSheet, imageX + 10U, captionY + 28U, captionRightX, telemetryLine, 1U,
                                        stopPassed ? secondaryTextColor : failAccentColor);
        }
    }

    return contactSheet;
}

} // namespace derivean::application::planetTour
