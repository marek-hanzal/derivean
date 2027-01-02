#include "planet-tour-verifier/fn/ParsePlanetTourArguments.hpp"
#include "planet-tour-verifier/fn/RunPlanetTourVerification.hpp"
#include "planet-tour-verifier/fn/SerializePlanetTourReport.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cmath>
#include <cstdio>
#include <exception>
#include <string_view>
#include <vector>

namespace {

void printCommandUsage() {
    std::fprintf(stderr,
                 "Usage: derivean-planet-tour-verifier [options]\n"
                 "  --output-sheet <path>       Contact-sheet PNG path (default: .out/tour/contact_sheet.png)\n"
                 "  --output-json <path>        JSON report path (default: .out/tour/latest.json)\n"
                 "  --save-tiles-dir <dir>      Optional directory for saving all 10 individual stop PNGs\n"
                 "  --archive <path>            Optional .drvplanet archive instead of Seed 42 SandboxShowcase\n"
                 "  --seed <integer>            Planet seed (default: 42)\n"
                 "  --surface-refinements <n>   Voronoi subdivision level in [3, 7] (default: 6)\n"
                 "  --tile-width <pixels>       Per-tile render width (default: 640)\n"
                 "  --tile-height <pixels>      Per-tile render height (default: 360)\n"
                 "  --warmup <frames>           Minimum warmup frames per stop (default: 12)\n"
                 "  --no-gpu-validation         Disable SDL_GPU debug/validation mode\n"
                 "  --help                      Print this message\n");
}

void printHumanVerificationSummary(const derivean::application::planetTour::PlanetTourVerificationReport& report) {
    using namespace derivean::application::planetTour;
    std::fprintf(stderr,
                 "[tour-verify] %s (%s / %s / rev=%s / validation=%s) | wall=%.2fs (startup=%.0fms)\n"
                 "[tour-verify] SUMMARY: HDR NaN=%zu Inf=%zu | GPU Validation Errors=%zu | Jolt Fall-Through=%zu | "
                 "RESULT=%s\n",
                 report.verifierName.c_str(), report.platformKey.c_str(), report.gpuDriverName.c_str(),
                 report.gitRevision.c_str(), report.gpuValidationEnabled ? "ON" : "OFF",
                 report.totalWallMilliseconds / 1000.0, report.startupMilliseconds,
                 report.totalHighDynamicRangeNotANumberPixels, report.totalHighDynamicRangeInfinityPixels,
                 report.totalGpuValidationErrorCount, report.totalJoltFallThroughCount,
                 report.passed ? "PASS" : "FAIL");
    for (const TourStopVerificationReport& stopReport : report.stopReports) {
        const std::size_t stopNotANumber = stopReport.sceneHighDynamicRangeAudit.notANumberPixelCount +
                                           stopReport.temporalAntialiasingAudit.notANumberPixelCount +
                                           stopReport.bloomMipZeroAudit.notANumberPixelCount;
        const std::size_t stopInfinity = stopReport.sceneHighDynamicRangeAudit.infinityPixelCount +
                                         stopReport.temporalAntialiasingAudit.infinityPixelCount +
                                         stopReport.bloomMipZeroAudit.infinityPixelCount;
        const auto cleanZero = [](double value, double threshold) noexcept {
            return (value == 0.0 || std::abs(value) < threshold) ? 0.0 : value;
        };
        std::fprintf(stderr,
                     "[tour-verify]   %-17s lat=%+6.2f lon=%+7.2f elev=%+7.1fm water=%5.1fm sun=%+5.1fdeg | "
                     "HDR(nan=%zu inf=%zu max=%.2f) | Jolt(sdfMin=%+.3fm drop=%+.2fm grounded=%d) | valErr=%zu | %s\n",
                     stopReport.pose.displayTitle.c_str(), cleanZero(stopReport.pose.latitudeDegrees, 5.0e-3),
                     cleanZero(stopReport.pose.longitudeDegrees, 5.0e-3),
                     cleanZero(stopReport.pose.groundElevationMeters, 5.0e-2),
                     cleanZero(stopReport.pose.waterDepthMeters, 5.0e-2),
                     cleanZero(stopReport.pose.solarElevationDegrees, 5.0e-2), stopNotANumber, stopInfinity,
                     stopReport.sceneHighDynamicRangeAudit.maximumFiniteRadiance,
                     cleanZero(stopReport.joltProbe.minimumSignedDistanceMeters, 5.0e-4),
                     cleanZero(stopReport.joltProbe.minimumDropBelowSettledMeters, 5.0e-3),
                     stopReport.joltProbe.endedGrounded ? 1 : 0, stopReport.gpuValidationErrorCount,
                     stopReport.passed ? "PASS" : "FAIL");
        for (const std::string& reason : stopReport.failureReasons) {
            std::fprintf(stderr, "[tour-verify]     FAILURE: %s\n", reason.c_str());
        }
    }
    std::fprintf(stderr, "[tour-verify] Contact sheet PNG: %s\n",
                 report.configuration.outputContactSheetPath.string().c_str());
    std::fprintf(stderr, "[tour-verify] JSON report:       %s\n",
                 report.configuration.outputReportPath.string().c_str());
}

struct ScopedSdlVideoRuntime {
    bool initialized = false;

    ScopedSdlVideoRuntime() noexcept : initialized(SDL_Init(SDL_INIT_VIDEO)) {
    }

    ~ScopedSdlVideoRuntime() {
        if (initialized) {
            SDL_Quit();
        }
    }

    ScopedSdlVideoRuntime(const ScopedSdlVideoRuntime&) = delete;
    ScopedSdlVideoRuntime& operator=(const ScopedSdlVideoRuntime&) = delete;
};

int runTourVerifierCommandLine(int argumentCount, char** argumentValues) {
    using namespace derivean::application::planetTour;

    std::vector<std::string_view> arguments;
    arguments.reserve(argumentCount > 1 ? static_cast<std::size_t>(argumentCount - 1) : 0U);
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        arguments.emplace_back(argumentValues[argumentIndex]);
    }

    auto parsedConfiguration = parsePlanetTourArguments(arguments);
    if (!parsedConfiguration) {
        std::fprintf(stderr, "[tour-verify] Error: %s\n", parsedConfiguration.error().c_str());
        printCommandUsage();
        return 2;
    }
    const PlanetTourConfiguration configuration = std::move(*parsedConfiguration);
    if (configuration.showHelpAndExit) {
        printCommandUsage();
        return 0;
    }

    std::expected<PlanetTourVerificationReport, std::string> verificationResult;
    {
        const ScopedSdlVideoRuntime videoRuntime{};
        if (!videoRuntime.initialized) {
            std::fprintf(stderr, "[tour-verify] SDL_Init failed: %s\n", SDL_GetError());
            return 1;
        }
        verificationResult = runPlanetTourVerification(configuration);
    }
    if (!verificationResult) {
        std::fprintf(stderr, "[tour-verify] Verification failed: %s\n", verificationResult.error().c_str());
        return 1;
    }

    const PlanetTourVerificationReport& report = *verificationResult;
    const nlohmann::json reportJson = serializePlanetTourReportToJson(report);
    if (auto writeResult = writePlanetTourJsonDocument(configuration.outputReportPath, reportJson); !writeResult) {
        std::fprintf(stderr, "[tour-verify] Failed writing JSON report: %s\n", writeResult.error().c_str());
        return 1;
    }

    printHumanVerificationSummary(report);
    return report.passed ? 0 : 1;
}

} // namespace

int main(int argumentCount, char** argumentValues) {
    try {
        return runTourVerifierCommandLine(argumentCount, argumentValues);
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[tour-verify] Unhandled exception: %s\n", failure.what());
        return 1;
    } catch (...) {
        std::fprintf(stderr, "[tour-verify] Unhandled unknown exception.\n");
        return 1;
    }
}
