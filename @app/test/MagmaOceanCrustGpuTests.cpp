// GPU contract and visual-audit suite for per-pixel authoritative magma-ocean crust and Planck blackbody emission:
// verifies chunk header packing, cold-world uniform isolation, rich non-Gouraud thermal color ramps, basalt slab
// micro-relief contrast, 1280x720 real-time frame rate on Year-0 magma ocean, and optional offscreen PNG captures.
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/fn/BuildMagmaCrustShaderUniforms.hpp"
#include "planet/service/PlanetControl.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkMagmaCrust.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <numbers>
#include <thread>
#include <vector>

namespace derivean::application::test {
namespace {

struct MagmaImageStatistics {
    double glowingOrangeFraction = 0.0;
    double crimsonEmberFraction = 0.0;
    double darkCrustMeanLuminance = 0.0;
    double darkCrustStandardDeviation = 0.0;
    std::uint64_t darkCrustPixelCount = 0U;
};

[[nodiscard]] bool waitMagmaPlanetPaused(PlanetControl& planet, int timeoutSeconds) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(timeoutSeconds);
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pollBackgroundState());
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

[[nodiscard]] bool verifyMagmaChunkHeaderPackingContract() noexcept {
    using namespace render::world;
    SurfaceChunkMagmaCrustAccumulator coldAccumulator{};
    if (packSurfaceChunkMagmaCrustHeaderWord(coldAccumulator) != 0.0f) {
        return false;
    }

    SurfaceChunkMagmaCrustAccumulator fullOceanAccumulator{};
    for (int row = 0; row < static_cast<int>(heightfieldVerticesPerSide); ++row) {
        for (int column = 0; column < static_cast<int>(heightfieldVerticesPerSide); ++column) {
            accumulateSurfaceChunkMagmaCrustVertex(fullOceanAccumulator, row, column, {1.0f, 1982.0f, false});
        }
    }
    const UnpackedSurfaceChunkMagmaCrustHeader unpackedFull =
        unpackSurfaceChunkMagmaCrustHeaderWord(packSurfaceChunkMagmaCrustHeaderWord(fullOceanAccumulator));
    const bool fullValid = unpackedFull.valid && unpackedFull.fullMagmaCoverage &&
                           std::abs(unpackedFull.bulkTemperatureKelvin - 1982.0f) <= 2.0f &&
                           unpackedFull.cornerMoltenPlateWeights[0U] >= 0.99f &&
                           unpackedFull.cornerMoltenPlateWeights[3U] >= 0.99f;

    SurfaceChunkMagmaCrustAccumulator bolideMixedAccumulator = fullOceanAccumulator;
    accumulateSurfaceChunkMagmaCrustVertex(bolideMixedAccumulator, 8, 8, {0.0f, 0.0f, true});
    const UnpackedSurfaceChunkMagmaCrustHeader unpackedBolide =
        unpackSurfaceChunkMagmaCrustHeaderWord(packSurfaceChunkMagmaCrustHeaderWord(bolideMixedAccumulator));
    return fullValid && unpackedBolide.valid && !unpackedBolide.fullMagmaCoverage;
}

[[nodiscard]] MagmaImageStatistics analyzeMagmaGroundRegion(const SDL_Surface& surface) noexcept {
    MagmaImageStatistics statistics{};
    const int startRow = (surface.h * 52) / 100;
    const int endRow = (surface.h * 90) / 100;
    const int startColumn = (surface.w * 10) / 100;
    const int endColumn = (surface.w * 90) / 100;
    std::uint64_t totalPixels = 0U, glowingPixels = 0U, crimsonPixels = 0U;
    double darkSum = 0.0, darkSquaredSum = 0.0;

    for (int row = startRow; row < endRow; ++row) {
        const auto* rowBytes = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = startColumn; column < endColumn; ++column) {
            const double red = static_cast<double>(rowBytes[column * 3 + 0]);
            const double green = static_cast<double>(rowBytes[column * 3 + 1]);
            const double blue = static_cast<double>(rowBytes[column * 3 + 2]);
            const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            ++totalPixels;
            if (red >= 175.0 && red > green + 20.0 && green > blue + 25.0) {
                ++glowingPixels;
            }
            if (red >= 55.0 && red < 205.0 && red > green * 1.65 && blue < 45.0) {
                ++crimsonPixels;
            }
            if (luminance < 52.0) {
                ++statistics.darkCrustPixelCount;
                darkSum += luminance;
                darkSquaredSum += luminance * luminance;
            }
        }
    }
    const double safeTotal = static_cast<double>(std::max<std::uint64_t>(totalPixels, 1U));
    statistics.glowingOrangeFraction = static_cast<double>(glowingPixels) / safeTotal;
    statistics.crimsonEmberFraction = static_cast<double>(crimsonPixels) / safeTotal;
    if (statistics.darkCrustPixelCount > 0U) {
        const double safeDark = static_cast<double>(statistics.darkCrustPixelCount);
        statistics.darkCrustMeanLuminance = darkSum / safeDark;
        const double variance = std::max(0.0, darkSquaredSum / safeDark - statistics.darkCrustMeanLuminance *
                                                                              statistics.darkCrustMeanLuminance);
        statistics.darkCrustStandardDeviation = std::sqrt(variance);
    }
    return statistics;
}

void saveMagmaAuditPng(const PresentedFrame::Surface& surface, const std::filesystem::path& directory,
                       const char* filename) {
    if (!surface || directory.empty()) {
        return;
    }
    std::filesystem::create_directories(directory);
    const auto path = directory / filename;
    if (SDL_SavePNG(surface.get(), path.string().c_str())) {
        std::printf("[magma-ocean-crust] saved %s\n", path.string().c_str());
    }
}

} // namespace

bool verifyMagmaOceanCrustGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyMagmaChunkHeaderPackingContract()) {
        return false;
    }
    const char* auditEnvironment = std::getenv("DERIVEAN_MAGMA_AUDIT_DIR");
    const std::filesystem::path auditDirectory = (auditEnvironment != nullptr && auditEnvironment[0] != '\0')
                                                     ? std::filesystem::path(auditEnvironment)
                                                     : std::filesystem::path{};

    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphicsDevice, 1280, 720, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);
    PresentedFrame frame;

    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 4U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;
    configuration.mixingAmplitude = 0.08;
    if (!scene.planet.start(configuration) || !waitMagmaPlanetPaused(scene.planet, 60)) {
        scene.releaseRenderResources();
        return false;
    }
    const auto snapshot = scene.planet.read().snapshot;
    const auto relief = snapshot ? engine::surfaceExplorer::prepareSurfaceRelief(*snapshot) : nullptr;
    if (!snapshot || !relief) {
        scene.releaseRenderResources();
        return false;
    }

    constexpr double latitudeRadians = -5.29 * std::numbers::pi / 180.0;
    constexpr double longitudeRadians = -70.64 * std::numbers::pi / 180.0;
    const core::Vector3Double landingDirection{
        std::cos(latitudeRadians) * std::cos(longitudeRadians),
        std::sin(latitudeRadians),
        std::cos(latitudeRadians) * std::sin(longitudeRadians),
    };

    bool passed = scene.planet.setDaylight(true).has_value();
    const auto activeUniforms = render::world::buildMagmaCrustShaderUniforms(
        engine::surfaceExplorer::SurfaceExplorer{}, snapshot->reference.meanSurfaceRadiusMeters, relief.get());
    engine::surfaceExplorer::SurfaceRelief coldRelief{};
    const auto inactiveUniforms = render::world::buildMagmaCrustShaderUniforms(
        engine::surfaceExplorer::SurfaceExplorer{}, snapshot->reference.meanSurfaceRadiusMeters, &coldRelief);
    passed &= (activeUniforms.stateParameters.x > 0.5f && activeUniforms.stateParameters.z >= 800.0f &&
               inactiveUniforms.stateParameters.x == 0.0f);

    auto captureView = [&](bool flying, double altitudeMeters, double yawRadians, double pitchRadians,
                           const char* filename, bool benchmarkFrames) -> PresentedFrame::Surface {
        passed &= scene.planet.enterLocalSurface(landingDirection, flying, altitudeMeters, yawRadians, pitchRadians)
                      .has_value();
        for (int warmup = 0; warmup < 36; ++warmup) {
            if (drawDesktop(graphicsDevice, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                passed = false;
                return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            }
        }
        auto image = frame.download();
        saveMagmaAuditPng(image, auditDirectory, filename);
        if (benchmarkFrames) {
            constexpr int sampleCount = 24;
            std::vector<double> frameMilliseconds;
            frameMilliseconds.reserve(sampleCount);
            for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
                const auto started = std::chrono::steady_clock::now();
                if (drawDesktop(graphicsDevice, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                    passed = false;
                    return image;
                }
                frameMilliseconds.push_back(
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
            }
            std::ranges::sort(frameMilliseconds);
            const double medianMilliseconds = frameMilliseconds[frameMilliseconds.size() / 2U];
            const double framesPerSecond = medianMilliseconds > 0.0 ? (1000.0 / medianMilliseconds) : 0.0;
            std::printf("[magma-ocean-crust] %s | median=%.2f ms (%.1f FPS) | chunks=%zu\n", filename,
                        medianMilliseconds, framesPerSecond, scene.planet.surfaceVisibleChunkCount());
            passed &= (medianMilliseconds < 18.0);
        }
        return image;
    };

    const auto walkHorizonImage = captureView(false, 0.1, 0.15, -0.22, "01_magma_walk_horizon.png", true);
    static_cast<void>(captureView(false, 0.1, 0.15, -0.46, "02_magma_walk_closeup.png", false));
    static_cast<void>(captureView(true, 28.0, 0.15, -0.32, "03_magma_aerial_28m.png", true));
    static_cast<void>(captureView(true, 160.0, 0.15, -0.26, "04_magma_high_160m.png", false));

    if (walkHorizonImage) {
        const MagmaImageStatistics statistics = analyzeMagmaGroundRegion(*walkHorizonImage);
        std::printf("[magma-ocean-crust] walk-stats glowing=%.3f crimson=%.3f darkMeanL=%.2f darkStdDev=%.2f "
                    "darkPixels=%llu\n",
                    statistics.glowingOrangeFraction, statistics.crimsonEmberFraction,
                    statistics.darkCrustMeanLuminance, statistics.darkCrustStandardDeviation,
                    static_cast<unsigned long long>(statistics.darkCrustPixelCount));
        passed &= statistics.glowingOrangeFraction > 0.03 && statistics.glowingOrangeFraction < 0.70 &&
                  statistics.crimsonEmberFraction > 0.004 && statistics.darkCrustPixelCount > 50'000U &&
                  statistics.darkCrustStandardDeviation > 5.0;
    } else {
        passed = false;
    }

    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
