#include "planet-tour-verifier/fn/RunPlanetTourVerification.hpp"

#include "desktop/schema/DesktopScene.hpp"
#include "device/fn/WriteSurfacePngFile.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-tour-verifier/constant/PlanetTourConstants.hpp"
#include "planet-tour-verifier/fn/ComposeContactSheetSurface.hpp"
#include "planet-tour-verifier/fn/ResolvePlanetTourStops.hpp"
#include "planet-tour-verifier/fn/RunSinglePlanetTourStop.hpp"
#include "planet-tour-verifier/service/GpuValidationLogCapture.hpp"
#include "resource/fn/ApplicationBuildMetadata.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <string>
#include <thread>
#include <vector>

namespace derivean::application::planetTour {
namespace {

[[nodiscard]] std::string detectCurrentPlatformKey() {
#if defined(__APPLE__) && defined(__aarch64__)
    return "macosx-arm64";
#elif defined(_WIN32) && defined(_M_X64)
    return "windows-x64";
#elif defined(__linux__) && defined(__x86_64__)
    return "linux-x64";
#else
    return "unknown";
#endif
}

[[nodiscard]] bool waitUntilPlanetIsPaused(PlanetControl& planetControl, int timeoutSeconds) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(timeoutSeconds);
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planetControl.pollBackgroundState());
        const auto status = planetControl.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot != nullptr) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    return false;
}

} // namespace

std::expected<PlanetTourVerificationReport, std::string> runPlanetTourVerification(
    const PlanetTourConfiguration& configuration) {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::PerformanceCore);

    const auto totalStarted = std::chrono::steady_clock::now();
    GpuValidationLogCapture validationLogCapture(true);

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(nullptr, configuration.enableGpuValidation)) {
        return std::unexpected("Failed initializing headless SDL_GPU GraphicsDevice.");
    }

    const char* const rawDriverName = SDL_GetGPUDeviceDriver(graphicsDevice.deviceHandle());
    PlanetTourVerificationReport report{};
    report.schemaVersion = planetTourReportSchemaVersion;
    report.verifierName = std::string(planetTourCanonicalName);
    report.gitRevision = std::string(applicationBuildCommitShortHash());
    report.platformKey = detectCurrentPlatformKey();
    report.gpuDriverName = rawDriverName != nullptr ? std::string(rawDriverName) : std::string("unknown");
    report.gpuValidationEnabled = graphicsDevice.gpuValidationEnabled();
    report.configuration = configuration;

    std::vector<OwnedRgb24Surface> capturedTileSurfaces;
    capturedTileSurfaces.reserve(planetTourStopCount);

    {
        DesktopScene scene;
        PresentedFrame presentedFrame;

        const auto failAndCleanup =
            [&](std::string message) -> std::expected<PlanetTourVerificationReport, std::string> {
            scene.releaseRenderResources();
            graphicsDevice.shutdown();
            return std::unexpected(std::move(message));
        };

        const auto startupStarted = std::chrono::steady_clock::now();
        if (configuration.archivePath.has_value()) {
            report.planetInitializationMode = "ArchiveCheckpoint";
            if (auto loaded =
                    scene.planet.loadPlanetArchive(PlanetStorageTarget{.archivePath = configuration.archivePath});
                !loaded) {
                return failAndCleanup("Failed loading planet archive: " + loaded.error());
            }
        } else {
            report.planetInitializationMode = "SandboxShowcase";
            engine::planetRun::Configuration planetConfiguration{};
            planetConfiguration.seed = configuration.planetSeed;
            planetConfiguration.surfaceRefinements = configuration.surfaceRefinements;
            planetConfiguration.stepCount = planetTourPlanetStepCount;
            planetConfiguration.targetStep = planetTourPlanetTargetStep;
            planetConfiguration.potentialTemperatureKelvin = planetTourMantlePotentialTemperatureKelvin;
            planetConfiguration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
            if (!scene.planet.start(planetConfiguration) || !waitUntilPlanetIsPaused(scene.planet, 60)) {
                return failAndCleanup("Failed initializing Seed 42 planet for tour verification.");
            }
        }

        if (auto daylightResult = scene.planet.setDaylight(true); !daylightResult) {
            return failAndCleanup("Failed enabling planetary daylight: " + daylightResult.error());
        }
        const auto snapshot = scene.planet.read().snapshot;
        if (!snapshot) {
            return failAndCleanup("Committed planet snapshot unavailable after startup.");
        }
        const auto preparedRelief = engine::surfaceExplorer::prepareSurfaceRelief(
            *snapshot, {}, scene.planet.sharedInteractiveWorkQueue().get());
        if (!preparedRelief) {
            return failAndCleanup("Failed preparing planetary surface relief for stop resolution.");
        }
        const std::uint64_t astronomySeed =
            snapshot->planetSeed != 0U ? snapshot->planetSeed : configuration.planetSeed;
        auto resolvedStops = resolvePlanetTourStops(*snapshot, *preparedRelief, astronomySeed);
        if (!resolvedStops || resolvedStops->size() != planetTourStopCount) {
            return failAndCleanup(resolvedStops ? "Resolved stop count did not equal 10." : resolvedStops.error());
        }
        report.startupMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startupStarted).count();

        report.stopReports.reserve(planetTourStopCount);
        for (const ResolvedTourStopPose& pose : *resolvedStops) {
            OwnedRgb24Surface tileSurface(nullptr, SDL_DestroySurface);
            TourStopVerificationReport stopReport = executeSinglePlanetTourStop(
                graphicsDevice, presentedFrame, scene, configuration, pose, validationLogCapture, tileSurface);
            capturedTileSurfaces.push_back(std::move(tileSurface));

            report.totalHighDynamicRangeNotANumberPixels += stopReport.sceneHighDynamicRangeAudit.notANumberPixelCount +
                                                            stopReport.temporalAntialiasingAudit.notANumberPixelCount +
                                                            stopReport.bloomMipZeroAudit.notANumberPixelCount;
            report.totalHighDynamicRangeInfinityPixels += stopReport.sceneHighDynamicRangeAudit.infinityPixelCount +
                                                          stopReport.temporalAntialiasingAudit.infinityPixelCount +
                                                          stopReport.bloomMipZeroAudit.infinityPixelCount;
            if (!stopReport.joltProbe.passed()) {
                ++report.totalJoltFallThroughCount;
            }
            report.stopReports.push_back(std::move(stopReport));
        }

        scene.releaseRenderResources();
    }
    graphicsDevice.shutdown();

    report.totalGpuValidationErrorCount = validationLogCapture.errorCount();
    report.gpuValidationMessages = validationLogCapture.snapshotCapturedErrors();
    report.totalWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - totalStarted).count();

    bool allStopsPassed = report.stopReports.size() == planetTourStopCount;
    for (const TourStopVerificationReport& stopReport : report.stopReports) {
        allStopsPassed &= stopReport.passed;
    }
    report.passed = allStopsPassed && report.totalHighDynamicRangeNotANumberPixels == 0U &&
                    report.totalHighDynamicRangeInfinityPixels == 0U && report.totalGpuValidationErrorCount == 0U &&
                    report.totalJoltFallThroughCount == 0U;

    std::vector<const SDL_Surface*> rawTilePointers;
    rawTilePointers.reserve(capturedTileSurfaces.size());
    for (const OwnedRgb24Surface& ownedSurface : capturedTileSurfaces) {
        rawTilePointers.push_back(ownedSurface.get());
    }
    const OwnedRgb24Surface contactSheet = composePlanetTourContactSheet(
        report, rawTilePointers, configuration.tileWidthPixels, configuration.tileHeightPixels);
    std::string contactSheetError;
    if (contactSheet && render::device::writeSurfaceToPngFile(contactSheet.get(), configuration.outputContactSheetPath,
                                                              &contactSheetError)) {
        report.contactSheetWritten = true;
    } else {
        report.contactSheetWritten = false;
        report.passed = false;
        return std::unexpected("Failed writing contact sheet PNG: " + contactSheetError);
    }

    return report;
}

} // namespace derivean::application::planetTour
