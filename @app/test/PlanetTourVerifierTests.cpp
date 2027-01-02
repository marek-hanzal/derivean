// Cohesion note (336 lines): single cohesive contract test suite covering all 5 Planet Tour Verifier pure components
// (bit-exact HDR decoders, CLI argument parsing, validation log classifier, Jolt fall-through evaluator, sheet/JSON).
#include "GpuContractTests.hpp"

#include "planet-tour-verifier/constant/PlanetTourConstants.hpp"
#include "planet-tour-verifier/fn/AuditHighDynamicRangePixels.hpp"
#include "planet-tour-verifier/fn/ComposeContactSheetSurface.hpp"
#include "planet-tour-verifier/fn/EvaluateJoltProbeOutcome.hpp"
#include "planet-tour-verifier/fn/ParsePlanetTourArguments.hpp"
#include "planet-tour-verifier/fn/SerializePlanetTourReport.hpp"
#include "planet-tour-verifier/service/GpuValidationLogCapture.hpp"

#include <SDL3/SDL.h>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] std::uint32_t packElevenElevenTenUnsignedFloatWord(std::uint32_t redElevenBits,
                                                                 std::uint32_t greenElevenBits,
                                                                 std::uint32_t blueTenBits) noexcept {
    return (redElevenBits & 0x7FFU) | ((greenElevenBits & 0x7FFU) << 11U) | ((blueTenBits & 0x3FFU) << 22U);
}

bool verifyHighDynamicRangeBitDecoders() {
    using namespace planetTour;

    // 1. R11G11B10_UFLOAT: 4x2 pixels with padded 256-byte row stride containing 0xFF garbage in padding columns.
    constexpr std::uint32_t widthPixels = 4U;
    constexpr std::uint32_t heightPixels = 2U;
    constexpr std::size_t paddedRowBytes = 256U;
    std::vector<std::uint8_t> packedBuffer(paddedRowBytes * heightPixels, 0xFFU);

    // Exponent=15, mantissa=0 => 1.0f in 11-bit (15<<6 = 0x3C0) and 10-bit (15<<5 = 0x1E0).
    // Max finite: exponent=30, mantissa=all-ones => 65024.0 (R/G) and 64512.0 (B).
    constexpr std::uint32_t unitElevenBitFloat = 15U << 6U;
    constexpr std::uint32_t unitTenBitFloat = 15U << 5U;
    constexpr std::uint32_t maximumFiniteElevenBitFloat = (30U << 6U) | 0x3FU;
    constexpr std::uint32_t maximumFiniteTenBitFloat = (30U << 5U) | 0x1FU;
    constexpr std::uint32_t infinityElevenBitFloat = 31U << 6U;
    constexpr std::uint32_t notANumberElevenBitFloat = (31U << 6U) | 1U;
    constexpr std::uint32_t infinityTenBitFloat = 31U << 5U;
    constexpr std::uint32_t notANumberTenBitFloat = (31U << 5U) | 1U;

    const auto writePackedFloatPixel = [&](std::uint32_t column, std::uint32_t row, std::uint32_t word) {
        std::memcpy(packedBuffer.data() + static_cast<std::size_t>(row) * paddedRowBytes +
                        static_cast<std::size_t>(column) * 4U,
                    &word, sizeof(word));
    };

    for (std::uint32_t row = 0U; row < heightPixels; ++row) {
        for (std::uint32_t column = 0U; column < widthPixels; ++column) {
            writePackedFloatPixel(
                column, row,
                packElevenElevenTenUnsignedFloatWord(unitElevenBitFloat, unitElevenBitFloat, unitTenBitFloat));
        }
    }
    writePackedFloatPixel(
        3U, 1U, packElevenElevenTenUnsignedFloatWord(maximumFiniteElevenBitFloat, 0U, maximumFiniteTenBitFloat));

    const HighDynamicRangeBufferAudit cleanPackedFloatAudit = auditHighDynamicRangePixelBuffer(
        packedBuffer, SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT, widthPixels, heightPixels, paddedRowBytes, "CleanR11");
    if (!cleanPackedFloatAudit.isZeroNotANumberAndInfinity() || cleanPackedFloatAudit.totalPixelCount != 8U ||
        cleanPackedFloatAudit.nonZeroPixelCount != 8U ||
        std::abs(cleanPackedFloatAudit.maximumFiniteRadiance - 65024.0) > 1.0) {
        return false;
    }

    // Inject 2 NaN pixels (red NaN, blue NaN) and 2 Inf pixels (green Inf, blue Inf).
    writePackedFloatPixel(
        0U, 0U, packElevenElevenTenUnsignedFloatWord(notANumberElevenBitFloat, unitElevenBitFloat, unitTenBitFloat));
    writePackedFloatPixel(
        1U, 0U, packElevenElevenTenUnsignedFloatWord(unitElevenBitFloat, infinityElevenBitFloat, unitTenBitFloat));
    writePackedFloatPixel(
        2U, 1U, packElevenElevenTenUnsignedFloatWord(unitElevenBitFloat, unitElevenBitFloat, notANumberTenBitFloat));
    writePackedFloatPixel(
        3U, 1U, packElevenElevenTenUnsignedFloatWord(unitElevenBitFloat, unitElevenBitFloat, infinityTenBitFloat));
    const HighDynamicRangeBufferAudit corruptedPackedFloatAudit =
        auditHighDynamicRangePixelBuffer(packedBuffer, SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT, widthPixels,
                                         heightPixels, paddedRowBytes, "CorruptedR11");
    if (corruptedPackedFloatAudit.isZeroNotANumberAndInfinity() ||
        corruptedPackedFloatAudit.notANumberPixelCount != 2U || corruptedPackedFloatAudit.infinityPixelCount != 2U) {
        return false;
    }

    // 2. R16G16B16A16_FLOAT: verify finite, negative, NaN, and +/-Inf detection with padded row stride.
    std::vector<std::uint8_t> halfBuffer(paddedRowBytes * 2U, 0xFFU);
    const auto writeHalfPixel = [&](std::uint32_t column, std::uint32_t row, std::uint16_t red, std::uint16_t green,
                                    std::uint16_t blue, std::uint16_t alpha) {
        const std::array<std::uint16_t, 4U> channels{red, green, blue, alpha};
        std::memcpy(halfBuffer.data() + static_cast<std::size_t>(row) * paddedRowBytes +
                        static_cast<std::size_t>(column) * 8U,
                    channels.data(), sizeof(channels));
    };
    const std::uint16_t oneHalf = engine::surfaceExplorer::encodeFloatToBinary16(1.0f);
    const std::uint16_t negativeHalf = engine::surfaceExplorer::encodeFloatToBinary16(-2.5f);
    constexpr std::uint16_t positiveInfinityHalf = 0x7C00U;
    constexpr std::uint16_t negativeInfinityHalf = 0xFC00U;
    constexpr std::uint16_t quietNotANumberHalf = 0x7E01U;

    writeHalfPixel(0U, 0U, oneHalf, oneHalf, oneHalf, oneHalf);
    writeHalfPixel(1U, 0U, negativeHalf, oneHalf, oneHalf, oneHalf);
    writeHalfPixel(0U, 1U, quietNotANumberHalf, oneHalf, oneHalf, oneHalf);
    writeHalfPixel(1U, 1U, oneHalf, positiveInfinityHalf, negativeInfinityHalf, oneHalf);

    const HighDynamicRangeBufferAudit halfAudit = auditHighDynamicRangePixelBuffer(
        halfBuffer, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, 2U, 2U, paddedRowBytes, "HalfFloat");
    return !halfAudit.isZeroNotANumberAndInfinity() && halfAudit.totalPixelCount == 4U &&
           halfAudit.notANumberPixelCount == 1U && halfAudit.infinityPixelCount == 1U &&
           halfAudit.negativeChannelPixelCount == 1U;
}

bool verifyArgumentParsing() {
    using namespace planetTour;
    const std::array<std::string_view, 17U> validArguments{{
        "--output-sheet",
        ".out/tour/custom_sheet.png",
        "--output-json",
        ".out/tour/custom.json",
        "--save-tiles-dir",
        ".out/tour/tiles",
        "--seed",
        "42",
        "--surface-refinements",
        "5",
        "--tile-width",
        "800",
        "--tile-height",
        "450",
        "--warmup",
        "16",
        "--no-gpu-validation",
    }};
    const auto parsed = parsePlanetTourArguments(validArguments);
    if (!parsed || parsed->outputContactSheetPath != ".out/tour/custom_sheet.png" ||
        parsed->outputReportPath != ".out/tour/custom.json" || !parsed->individualTilesDirectoryPath.has_value() ||
        parsed->planetSeed != 42U || parsed->surfaceRefinements != 5U || parsed->tileWidthPixels != 800U ||
        parsed->tileHeightPixels != 450U || parsed->warmupFrameCount != 16U || parsed->enableGpuValidation) {
        return false;
    }

    const std::array<std::string_view, 2U> invalidWidth{{"--tile-width", "32"}};
    const std::array<std::string_view, 2U> invalidRefinements{{"--surface-refinements", "9"}};
    const std::array<std::string_view, 1U> unknownFlag{{"--unknown-tour-flag"}};
    return !parsePlanetTourArguments(invalidWidth).has_value() &&
           !parsePlanetTourArguments(invalidRefinements).has_value() &&
           !parsePlanetTourArguments(unknownFlag).has_value();
}

bool verifyValidationLogCaptureClassifier() {
    using namespace planetTour;
    GpuValidationLogCapture capture(false);
    capture.recordLogMessage(SDL_LOG_CATEGORY_GPU, SDL_LOG_PRIORITY_INFO, "SDL_GPUDriver: metal");
    capture.recordLogMessage(SDL_LOG_CATEGORY_APPLICATION, SDL_LOG_PRIORITY_WARN, "Benign app notice");
    if (capture.errorCount() != 0U) {
        return false;
    }
    capture.recordLogMessage(SDL_LOG_CATEGORY_GPU, SDL_LOG_PRIORITY_WARN, "Metal validation warning");
    capture.recordLogMessage(SDL_LOG_CATEGORY_GPU, SDL_LOG_PRIORITY_ERROR, "Vulkan validation error");
    capture.recordLogMessage(SDL_LOG_CATEGORY_ASSERT, SDL_LOG_PRIORITY_WARN, "Assertion warning");
    capture.recordLogMessage(SDL_LOG_CATEGORY_RENDER, SDL_LOG_PRIORITY_ERROR, "Render error");
    return capture.errorCount() == 4U && capture.snapshotCapturedErrors().size() == 4U;
}

bool verifyJoltFallThroughEvaluator() {
    using namespace planetTour;

    engine::surfaceExplorer::LocalSignedDistanceCollisionField bubble{};
    bubble.signedDistanceHalfValues.assign(16U, engine::surfaceExplorer::encodeFloatToBinary16(0.25f));
    bubble.signedDistanceHalfValues[3U] = 0x7E01U;
    bubble.signedDistanceHalfValues[7U] = 0x7C00U;
    const SignedDistanceBubbleAudit bubbleAudit = auditSignedDistanceCollisionBubble(bubble);
    if (bubbleAudit.notANumberCount != 1U || bubbleAudit.infinityCount != 1U) {
        return false;
    }

    JoltCollisionProbeReport cleanProbe{};
    cleanProbe.volumetricFieldReady = true;
    cleanProbe.minimumSignedDistanceMeters = -0.02;
    cleanProbe.minimumDropBelowSettledMeters = -0.05;
    cleanProbe.minimumPostSettleRadialVelocityMetersPerSecond = -4.2;
    cleanProbe.settledGroundedBeforeJump = true;
    cleanProbe.endedGrounded = true;
    finalizeJoltProbeReport(cleanProbe);
    if (!cleanProbe.passed()) {
        return false;
    }

    JoltCollisionProbeReport tunneledProbe = cleanProbe;
    tunneledProbe.minimumSignedDistanceMeters = -0.85;
    finalizeJoltProbeReport(tunneledProbe);

    JoltCollisionProbeReport freeFallProbe = cleanProbe;
    freeFallProbe.minimumPostSettleRadialVelocityMetersPerSecond = -19.5;
    finalizeJoltProbeReport(freeFallProbe);

    JoltCollisionProbeReport sunkProbe = cleanProbe;
    sunkProbe.minimumDropBelowSettledMeters = -4.5;
    finalizeJoltProbeReport(sunkProbe);

    JoltCollisionProbeReport bubbleExitProbe = cleanProbe;
    bubbleExitProbe.exitedCollisionBubbleBottom = true;
    finalizeJoltProbeReport(bubbleExitProbe);

    JoltCollisionProbeReport ungroundedProbe = cleanProbe;
    ungroundedProbe.endedGrounded = false;
    finalizeJoltProbeReport(ungroundedProbe);

    JoltCollisionProbeReport unsampledBubbleProbe = cleanProbe;
    unsampledBubbleProbe.minimumSignedDistanceMeters = std::numeric_limits<double>::infinity();
    finalizeJoltProbeReport(unsampledBubbleProbe);

    return !tunneledProbe.passed() && !freeFallProbe.passed() && !sunkProbe.passed() && !bubbleExitProbe.passed() &&
           !ungroundedProbe.passed() && !unsampledBubbleProbe.passed();
}

bool verifyContactSheetCompositionAndJson() {
    using namespace planetTour;
    PlanetTourVerificationReport report{};
    report.schemaVersion = planetTourReportSchemaVersion;
    report.verifierName = std::string(planetTourCanonicalName);
    report.gitRevision = "unitrev";
    report.platformKey = "macosx-arm64";
    report.gpuDriverName = "metal";
    report.gpuValidationEnabled = true;
    report.planetInitializationMode = "SandboxShowcase";
    report.contactSheetWritten = true;
    report.passed = false;
    report.totalJoltFallThroughCount = 1U;

    std::vector<OwnedRgb24Surface> ownedTiles;
    std::vector<const SDL_Surface*> rawTiles;
    ownedTiles.reserve(planetTourStopCount);
    rawTiles.reserve(planetTourStopCount);

    constexpr std::uint32_t tileWidth = 160U;
    constexpr std::uint32_t tileHeight = 90U;
    for (std::size_t stopIndex = 0U; stopIndex < planetTourStopCount; ++stopIndex) {
        OwnedRgb24Surface tile(
            SDL_CreateSurface(static_cast<int>(tileWidth), static_cast<int>(tileHeight), SDL_PIXELFORMAT_RGB24),
            SDL_DestroySurface);
        if (!tile) {
            return false;
        }
        detail::fillSurfaceRectangleRgb24(
            *tile, 0U, 0U, tileWidth, tileHeight,
            ContactSheetColor{static_cast<std::uint8_t>(20U + stopIndex * 20U), 90U, 140U});
        rawTiles.push_back(tile.get());
        ownedTiles.push_back(std::move(tile));

        TourStopVerificationReport stopReport{};
        stopReport.pose.stopIndex = static_cast<std::uint32_t>(stopIndex);
        stopReport.pose.stableIdentifier = "stop-" + std::to_string(stopIndex);
        stopReport.pose.displayTitle = (stopIndex == 0U) ? "01 OVERLONG STOP TITLE VERIFYING CAPTION CLIPPING"
                                                         : ("STOP " + std::to_string(stopIndex + 1U));
        stopReport.sceneHighDynamicRangeAudit.present = true;
        stopReport.sceneHighDynamicRangeAudit.readbackSucceeded = true;
        stopReport.sceneHighDynamicRangeAudit.totalPixelCount = tileWidth * tileHeight;
        stopReport.bloomMipZeroAudit.present = true;
        stopReport.bloomMipZeroAudit.readbackSucceeded = true;
        stopReport.bloomMipZeroAudit.totalPixelCount = (tileWidth / 2U) * (tileHeight / 2U);
        stopReport.joltProbe.volumetricFieldReady = true;
        stopReport.joltProbe.settledGroundedBeforeJump = true;
        stopReport.joltProbe.endedGrounded = (stopIndex != 9U);
        finalizeJoltProbeReport(stopReport.joltProbe);
        stopReport.screenshotCaptured = true;
        stopReport.passed = (stopIndex != 9U);
        report.stopReports.push_back(std::move(stopReport));
    }

    const OwnedRgb24Surface sheet = composePlanetTourContactSheet(report, rawTiles, tileWidth, tileHeight);
    const std::uint32_t expectedWidth = 2U * contactSheetOuterMarginPixels +
                                        planetTourGridColumnCount * (tileWidth + 2U * contactSheetTileBorderPixels) +
                                        (planetTourGridColumnCount - 1U) * contactSheetTileGapPixels;
    const std::uint32_t expectedHeight =
        2U * contactSheetOuterMarginPixels + contactSheetHeaderBannerHeightPixels + contactSheetTileGapPixels +
        planetTourGridRowCount *
            (tileHeight + contactSheetTileCaptionHeightPixels + 2U * contactSheetTileBorderPixels) +
        (planetTourGridRowCount - 1U) * contactSheetTileGapPixels;
    if (!sheet || sheet->w != static_cast<int>(expectedWidth) || sheet->h != static_cast<int>(expectedHeight)) {
        return false;
    }

    // Verify narrow-tile (160x90) overlong titles and telemetry clip strictly inside tile 0 without bleeding onto
    // tile 0's right border or the canvas gap between column 0 and column 1.
    const std::uint32_t cellWidthPixels = tileWidth + 2U * contactSheetTileBorderPixels;
    const std::uint32_t gridOriginY =
        contactSheetOuterMarginPixels + contactSheetHeaderBannerHeightPixels + contactSheetTileGapPixels;
    const std::uint32_t captionOriginY = gridOriginY + contactSheetTileBorderPixels + tileHeight;
    const std::uint32_t gapStartX = contactSheetOuterMarginPixels + cellWidthPixels;
    const auto* const sheetBytes = static_cast<const std::uint8_t*>(sheet->pixels);
    for (std::uint32_t rowIndex = captionOriginY; rowIndex < captionOriginY + contactSheetTileCaptionHeightPixels;
         ++rowIndex) {
        const std::uint8_t* const rowPointer = sheetBytes + static_cast<std::size_t>(rowIndex) * sheet->pitch;
        for (std::uint32_t gapOffset = 0U; gapOffset < contactSheetTileGapPixels; ++gapOffset) {
            const std::uint8_t* const gapPixel = rowPointer + static_cast<std::size_t>(gapStartX + gapOffset) * 3U;
            if (gapPixel[0] != 11U || gapPixel[1] != 15U || gapPixel[2] != 22U) {
                return false;
            }
        }
    }

    const nlohmann::json reportJson = serializePlanetTourReportToJson(report);
    return reportJson.contains("summary") && reportJson["summary"]["stopCount"] == planetTourStopCount &&
           reportJson["summary"]["hdrNanPixelCount"] == 0U && reportJson["summary"]["hdrInfPixelCount"] == 0U &&
           reportJson["summary"]["gpuValidationErrorCount"] == 0U &&
           reportJson["summary"]["joltFallThroughCount"] == 1U && reportJson["summary"]["passed"] == false &&
           reportJson.contains("stops") && reportJson["stops"].size() == planetTourStopCount;
}

} // namespace

bool verifyPlanetTourVerifierContracts(render::device::GraphicsDevice&) {
    const bool decodersPassed = verifyHighDynamicRangeBitDecoders();
    const bool argumentsPassed = verifyArgumentParsing();
    const bool logCapturePassed = verifyValidationLogCaptureClassifier();
    const bool joltEvaluatorPassed = verifyJoltFallThroughEvaluator();
    const bool sheetAndJsonPassed = verifyContactSheetCompositionAndJson();
    const bool passed =
        decodersPassed && argumentsPassed && logCapturePassed && joltEvaluatorPassed && sheetAndJsonPassed;
    std::printf("[planet-tour-verifier] decoders=%d arguments=%d logCapture=%d joltEvaluator=%d sheetJson=%d pass=%d\n",
                decodersPassed ? 1 : 0, argumentsPassed ? 1 : 0, logCapturePassed ? 1 : 0, joltEvaluatorPassed ? 1 : 0,
                sheetAndJsonPassed ? 1 : 0, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
