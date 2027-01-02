#pragma once

#include "desktop/schema/DesktopScene.hpp"
#include "device/fn/AnalyzeSurfaceLuminance.hpp"
#include "device/fn/WriteSurfacePngFile.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-tour-verifier/constant/PlanetTourConstants.hpp"
#include "planet-tour-verifier/fn/ComposeContactSheetSurface.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "planet-tour-verifier/fn/RenderCleanSurfaceFrame.hpp"
#include "planet-tour-verifier/fn/VerifyJoltSurfaceGrounding.hpp"
#include "planet-tour-verifier/schema/PlanetTourConfiguration.hpp"
#include "planet-tour-verifier/schema/ResolvedTourStopPose.hpp"
#include "planet-tour-verifier/schema/TourStopVerificationReport.hpp"
#include "planet-tour-verifier/service/GpuValidationLogCapture.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <string>
#include <utility>

namespace derivean::application::planetTour {

namespace detail {

inline void recordStopAuditFailures(TourStopVerificationReport& stopReport, bool temporalAntialiasingRequired) {
    const auto checkAudit = [&](const HighDynamicRangeBufferAudit& audit, bool required) {
        if (!audit.present) {
            if (required) {
                stopReport.failureReasons.push_back(audit.bufferLabel + " texture was not allocated.");
            }
            return;
        }
        if (!audit.readbackSucceeded) {
            stopReport.failureReasons.push_back(audit.bufferLabel + " GPU readback failed.");
            return;
        }
        if (audit.notANumberPixelCount > 0U || audit.infinityPixelCount > 0U) {
            stopReport.failureReasons.push_back(std::format("{} contained NaN={} Inf={} pixels.", audit.bufferLabel,
                                                            audit.notANumberPixelCount, audit.infinityPixelCount));
        }
    };

    checkAudit(stopReport.sceneHighDynamicRangeAudit, true);
    checkAudit(stopReport.temporalAntialiasingAudit, temporalAntialiasingRequired);
    checkAudit(stopReport.bloomMipZeroAudit, true);

    if (!stopReport.screenshotCaptured) {
        stopReport.failureReasons.push_back("Failed downloading SDR RGB24 tile screenshot.");
    }
    if (stopReport.gpuValidationErrorCount > 0U) {
        stopReport.failureReasons.push_back(
            std::format("Detected {} GPU validation error(s) during stop.", stopReport.gpuValidationErrorCount));
    }
    if (!stopReport.joltProbe.passed()) {
        stopReport.failureReasons.push_back("Jolt probe failed: " + stopReport.joltProbe.failureReason);
    }
    stopReport.passed = stopReport.failureReasons.empty();
}

} // namespace detail

// Executes one Planet Tour stop end-to-end: scenic warmup, live-time wave/flow frames, bit-exact HDR readback audits
// (SceneHDR + TemporalAntialiasingHDR + BloomMip0), SDR tile capture, and live Jolt WALK fall-through verification.
[[nodiscard]] inline TourStopVerificationReport executeSinglePlanetTourStop(
    render::device::GraphicsDevice& graphicsDevice, PresentedFrame& presentedFrame, DesktopScene& scene,
    const PlanetTourConfiguration& configuration, const ResolvedTourStopPose& pose,
    const GpuValidationLogCapture& validationLogCapture, OwnedRgb24Surface& capturedTileSurfaceOut) {
    const auto stopStarted = std::chrono::steady_clock::now();
    const std::size_t validationErrorsBeforeStop = validationLogCapture.errorCount();
    capturedTileSurfaceOut.reset();

    TourStopVerificationReport stopReport{};
    stopReport.pose = pose;
    stopReport.sceneHighDynamicRangeAudit.bufferLabel = "SceneHDR";
    stopReport.temporalAntialiasingAudit.bufferLabel = "TemporalAntialiasingHDR";
    stopReport.bloomMipZeroAudit.bufferLabel = "BloomMip0";

    if (auto enterResult =
            scene.planet.enterLocalSurface(pose.landingDirectionUnit, pose.scenicFlying, pose.scenicAltitudeMeters,
                                           pose.yawRadians, pose.pitchRadians, pose.localElapsedSeconds);
        !enterResult) {
        stopReport.failureReasons.push_back("enterLocalSurface failed: " + enterResult.error());
    } else {
        const std::uint32_t maximumWarmup = std::max(configuration.warmupFrameCount, planetTourMaximumWarmupFrameCount);
        bool scenicDrawSucceeded = true;
        for (std::uint32_t warmupIndex = 0U; warmupIndex < maximumWarmup; ++warmupIndex) {
            if (!renderCleanSurfaceFrame(graphicsDevice, presentedFrame, scene, configuration.tileWidthPixels,
                                         configuration.tileHeightPixels)) {
                scenicDrawSucceeded = false;
                stopReport.failureReasons.push_back("Scenic warmup render failed.");
                break;
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            if ((warmupIndex + 1U) >= configuration.warmupFrameCount &&
                !scene.surfaceRenderer.hasPendingProgressiveChunks()) {
                break;
            }
        }
        if (scenicDrawSucceeded) {
            for (std::uint32_t liveIndex = 0U; liveIndex < planetTourLiveTimeWarmupFrameCount; ++liveIndex) {
                if (auto liveStep = scene.planet.stepSurfaceLiveTime(planetTourStepDeltaSeconds); !liveStep) {
                    scenicDrawSucceeded = false;
                    stopReport.failureReasons.push_back("stepSurfaceLiveTime failed: " + liveStep.error());
                    break;
                }
                if (!renderCleanSurfaceFrame(graphicsDevice, presentedFrame, scene, configuration.tileWidthPixels,
                                             configuration.tileHeightPixels)) {
                    scenicDrawSucceeded = false;
                    stopReport.failureReasons.push_back("Scenic live-time render failed.");
                    break;
                }
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
        }

        if (scenicDrawSucceeded) {
            const auto& highDynamicRangeBloom = scene.surfaceRenderer.hdrBloomPostProcess();
            stopReport.sceneHighDynamicRangeAudit = downloadAndAuditHighDynamicRangeTexture(
                graphicsDevice.deviceHandle(), highDynamicRangeBloom.hdrSceneTexture(),
                highDynamicRangeBloom.hdrSceneFormat(), highDynamicRangeBloom.hdrSceneWidthPixels(),
                highDynamicRangeBloom.hdrSceneHeightPixels(), "SceneHDR");

            const auto& temporalRenderer = scene.surfaceRenderer.temporalAntialiasingRenderer();
            if (SDL_GPUTexture* const resolvedTemporalTexture = temporalRenderer.currentResolvedColorTexture();
                resolvedTemporalTexture != nullptr) {
                stopReport.temporalAntialiasingAudit = downloadAndAuditHighDynamicRangeTexture(
                    graphicsDevice.deviceHandle(), resolvedTemporalTexture,
                    temporalRenderer.resources().historyColorFormat, temporalRenderer.resources().widthPixels,
                    temporalRenderer.resources().heightPixels, "TemporalAntialiasingHDR");
            } else {
                stopReport.temporalAntialiasingAudit.present = false;
            }

            stopReport.bloomMipZeroAudit = downloadAndAuditHighDynamicRangeTexture(
                graphicsDevice.deviceHandle(), highDynamicRangeBloom.bloomMipTexture(0U),
                highDynamicRangeBloom.bloomMipFormat(), highDynamicRangeBloom.bloomMipWidthPixels(0U),
                highDynamicRangeBloom.bloomMipHeightPixels(0U), "BloomMip0");

            OwnedRgb24Surface tileSurface = presentedFrame.download();
            if (tileSurface && tileSurface->format == SDL_PIXELFORMAT_RGB24) {
                stopReport.screenshotCaptured = true;
                stopReport.scenicMeanSurfaceLuminance =
                    render::device::analyzeRgb24SurfaceLuminance(*tileSurface).meanLuminance;
                if (configuration.individualTilesDirectoryPath.has_value()) {
                    const std::filesystem::path individualPath =
                        *configuration.individualTilesDirectoryPath /
                        std::format("{:02d}_{}.png", pose.stopIndex + 1U, pose.stableIdentifier);
                    std::string pngWriteError;
                    if (!render::device::writeSurfaceToPngFile(tileSurface.get(), individualPath, &pngWriteError)) {
                        stopReport.failureReasons.push_back("Failed writing individual tile PNG '" +
                                                            individualPath.string() + "': " + pngWriteError);
                    }
                }
                capturedTileSurfaceOut = std::move(tileSurface);
            }
        }

        stopReport.joltProbe = verifyJoltSurfaceGroundingAtStop(
            graphicsDevice, presentedFrame, scene, pose, configuration.tileWidthPixels, configuration.tileHeightPixels);
    }

    stopReport.gpuValidationErrorCount = validationLogCapture.errorCount() - validationErrorsBeforeStop;
    stopReport.stopWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stopStarted).count();
    detail::recordStopAuditFailures(stopReport, scene.planet.surfaceState().temporalAntialiasingEnabled);
    return stopReport;
}

} // namespace derivean::application::planetTour
