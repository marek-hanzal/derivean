// Cohesive derivean-catalog CLI entry point (256 lines): prints usage, validates all runtime flags and numeric
// overrides, and dispatches headless capture or interactive lookdev execution.
#include "application/schema/CatalogRuntimeOptions.hpp"
#include "application/service/CatalogApplication.hpp"
#include "device/fn/ParseCommandLineNumber.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <exception>
#include <string>
#include <string_view>

namespace {

constexpr const char* catalogLogPrefix = "[catalog]";

void printCatalogUsage() {
    std::fprintf(
        stdout, "Usage: derivean-catalog [options]\n"
                "  --specimen <id>        Start with or render only the specified specimen identifier\n"
                "  --macro-variant <name> Select 10x10 km macro variant (alpine, alpine_gorge, highlands, tableland, "
                "caldera, alluvial, coastal, dunes, effusive, karst, exfoliation, foothills)\n"
                "  --render-all <dir>     Headless self-verification: render specimens to PNGs and report timings\n"
                "  --screenshot <png>     Headless capture: render selected specimen directly to a PNG file\n"
                "  --capture <png>        Alias for --screenshot <png>\n"
                "  --no-ui                Hide left sidebar and HUD overlays (pure 3D turntable viewport)\n"
                "  --ui-tab <tab>         Select initial left sidebar tab (catalogue, lighting)\n"
                "  --hide-panel           Start with left sidebar panel collapsed while keeping HUD overlays\n"
                "  --clay                 Enable neutral matte grey Clay Mode shading without textures or normal maps\n"
                "  --grid                 Enable always-visible flat halving scale-reference grid overlay\n"
                "  --no-grid              Disable flat halving scale-reference grid overlay at startup\n"
                "  --width <pixels>       Viewport width in pixels (default: 1440)\n"
                "  --height <pixels>      Viewport height in pixels (default: 900)\n"
                "  --frames <count>       Benchmark frames per specimen in headless capture mode (default: 12)\n"
                "  --camera-distance <m>  Override default camera distance in meters\n"
                "  --camera-azimuth <deg> Override default camera azimuth in degrees\n"
                "  --camera-elevation <d> Override default camera elevation in degrees\n"
                "  --camera-target-x <m>  Override default camera target east X in meters\n"
                "  --camera-target-y <m>  Override default camera target height in meters\n"
                "  --camera-target-z <m>  Override default camera target south Z in meters\n"
                "  --sun-azimuth <deg>    Override default sun azimuth in degrees\n"
                "  --sun-elevation <deg>  Override default sun elevation in degrees\n"
                "  --matter-class <0..27> Override active material class index on turntable specimens\n"
                "  --help                 Print this usage summary\n");
}

[[nodiscard]] bool parseCatalogArguments(int argumentCount, char** argumentValues,
                                         derivean::catalog::CatalogRuntimeOptions& optionsOut, bool& showHelpOut) {
    for (int index = 1; index < argumentCount; ++index) {
        const std::string_view argument = argumentValues[index];
        if (argument == "--help" || argument == "-h") {
            showHelpOut = true;
            return true;
        }
        if (argument == "--no-ui") {
            optionsOut.hideUserInterface = true;
        } else if (argument == "--hide-panel") {
            optionsOut.hideSidebarPanel = true;
        } else if (argument == "--ui-tab" && index + 1 < argumentCount) {
            const std::string_view tabName = argumentValues[++index];
            if (tabName == "catalogue") {
                optionsOut.initialSidebarTab = derivean::catalog::CatalogSidebarTabKind::Catalogue;
            } else if (tabName == "lighting") {
                optionsOut.initialSidebarTab = derivean::catalog::CatalogSidebarTabKind::Lighting;
            } else {
                std::fprintf(stderr, "[catalog] Unknown --ui-tab: %s (expected catalogue or lighting)\n",
                             argumentValues[index]);
                return false;
            }
        } else if (argument == "--clay") {
            optionsOut.clayGeometryMode = true;
        } else if (argument == "--grid") {
            optionsOut.referenceGridEnabledOverride = true;
        } else if (argument == "--no-grid") {
            optionsOut.referenceGridEnabledOverride = false;
        } else if (argument == "--render-all" && index + 1 < argumentCount) {
            optionsOut.renderAllOutputDirectory = std::filesystem::path(argumentValues[++index]);
        } else if ((argument == "--screenshot" || argument == "--capture") && index + 1 < argumentCount) {
            optionsOut.captureOutputFilePath = std::filesystem::path(argumentValues[++index]);
        } else if (argument == "--specimen" && index + 1 < argumentCount) {
            optionsOut.singleSpecimenIdentifier = std::string(argumentValues[++index]);
        } else if (argument == "--macro-variant" && index + 1 < argumentCount) {
            const std::string_view variantName = argumentValues[++index];
            if (variantName == "alpine" || variantName == "macro_alpine_massif" ||
                variantName == "macro_mountain_range") {
                optionsOut.singleSpecimenIdentifier = "macro_alpine_massif";
            } else if (variantName == "highlands" || variantName == "macro_eroded_highlands") {
                optionsOut.singleSpecimenIdentifier = "macro_eroded_highlands";
            } else if (variantName == "tableland" || variantName == "macro_faulted_tableland") {
                optionsOut.singleSpecimenIdentifier = "macro_faulted_tableland";
            } else if (variantName == "caldera" || variantName == "caldera_cone" || variantName == "stratocone" ||
                       variantName == "macro_caldera_cone") {
                optionsOut.singleSpecimenIdentifier = "macro_caldera_cone";
            } else if (variantName == "alluvial" || variantName == "fluvial" || variantName == "alluvial_basin" ||
                       variantName == "macro_alluvial_basin") {
                optionsOut.singleSpecimenIdentifier = "macro_alluvial_basin";
            } else if (variantName == "coastal" || variantName == "headland" || variantName == "coastal_headland" ||
                       variantName == "macro_coastal_headland") {
                optionsOut.singleSpecimenIdentifier = "macro_coastal_headland";
            } else if (variantName == "dunes" || variantName == "aeolian" || variantName == "aeolian_dunes" ||
                       variantName == "macro_aeolian_dunes") {
                optionsOut.singleSpecimenIdentifier = "macro_aeolian_dunes";
            } else if (variantName == "effusive" || variantName == "fissure" || variantName == "effusive_fissure" ||
                       variantName == "macro_effusive_fissure") {
                optionsOut.singleSpecimenIdentifier = "macro_effusive_fissure";
            } else if (variantName == "karst" || variantName == "dissolution" || variantName == "towers" ||
                       variantName == "soluble_towers" || variantName == "macro_soluble_towers") {
                optionsOut.singleSpecimenIdentifier = "macro_soluble_towers";
            } else if (variantName == "exfoliation" || variantName == "dome" || variantName == "periglacial" ||
                       variantName == "exfoliation_dome" || variantName == "macro_exfoliation_dome") {
                optionsOut.singleSpecimenIdentifier = "macro_exfoliation_dome";
            } else if (variantName == "alpine_gorge" || variantName == "gorge" || variantName == "bergsturz" ||
                       variantName == "alpine_fault_gorge" || variantName == "fault_gorge" ||
                       variantName == "macro_alpine_fault_gorge") {
                optionsOut.singleSpecimenIdentifier = "macro_alpine_fault_gorge";
            } else if (variantName == "foothills" || variantName == "hills" || variantName == "rolling_foothills" ||
                       variantName == "macro_rolling_foothills") {
                optionsOut.singleSpecimenIdentifier = "macro_rolling_foothills";
            } else {
                std::fprintf(stderr,
                             "[catalog] Unknown --macro-variant: %s (expected alpine, alpine_gorge, highlands, "
                             "tableland, caldera, alluvial, coastal, dunes, effusive, karst, exfoliation, foothills)\n",
                             argumentValues[index]);
                return false;
            }
        } else if (argument == "--width" && index + 1 < argumentCount) {
            if (!derivean::render::device::parseClampedViewportDimension(
                    argumentValues[++index], catalogLogPrefix, "--width", 320L, optionsOut.viewportWidthPixels)) {
                return false;
            }
        } else if (argument == "--height" && index + 1 < argumentCount) {
            if (!derivean::render::device::parseClampedViewportDimension(
                    argumentValues[++index], catalogLogPrefix, "--height", 240L, optionsOut.viewportHeightPixels)) {
                return false;
            }
        } else if (argument == "--frames" && index + 1 < argumentCount) {
            long parsedFrames = 0;
            if (!derivean::render::device::parseStrictSignedLong(argumentValues[++index], catalogLogPrefix, "--frames",
                                                                 parsedFrames)) {
                return false;
            }
            optionsOut.benchmarkFramesPerSpecimen = static_cast<std::uint32_t>(std::max(1L, parsedFrames));
        } else if (argument == "--camera-distance" && index + 1 < argumentCount) {
            float parsedValue = 0.0f;
            if (!derivean::render::device::parseStrictFiniteFloat(argumentValues[++index], catalogLogPrefix,
                                                                  "--camera-distance", parsedValue)) {
                return false;
            }
            optionsOut.cameraDistanceOverrideMeters = parsedValue;
        } else if (argument == "--camera-azimuth" && index + 1 < argumentCount) {
            float parsedValue = 0.0f;
            if (!derivean::render::device::parseStrictFiniteFloat(argumentValues[++index], catalogLogPrefix,
                                                                  "--camera-azimuth", parsedValue)) {
                return false;
            }
            optionsOut.cameraAzimuthOverrideDegrees = parsedValue;
        } else if (argument == "--camera-elevation" && index + 1 < argumentCount) {
            float parsedValue = 0.0f;
            if (!derivean::render::device::parseStrictFiniteFloat(argumentValues[++index], catalogLogPrefix,
                                                                  "--camera-elevation", parsedValue)) {
                return false;
            }
            optionsOut.cameraElevationOverrideDegrees = parsedValue;
        } else if (argument == "--camera-target-x" && index + 1 < argumentCount) {
            float parsedValue = 0.0f;
            if (!derivean::render::device::parseStrictFiniteFloat(argumentValues[++index], catalogLogPrefix,
                                                                  "--camera-target-x", parsedValue)) {
                return false;
            }
            optionsOut.cameraTargetXOverrideMeters = parsedValue;
        } else if (argument == "--camera-target-y" && index + 1 < argumentCount) {
            float parsedValue = 0.0f;
            if (!derivean::render::device::parseStrictFiniteFloat(argumentValues[++index], catalogLogPrefix,
                                                                  "--camera-target-y", parsedValue)) {
                return false;
            }
            optionsOut.cameraTargetHeightOverrideMeters = parsedValue;
        } else if (argument == "--camera-target-z" && index + 1 < argumentCount) {
            float parsedValue = 0.0f;
            if (!derivean::render::device::parseStrictFiniteFloat(argumentValues[++index], catalogLogPrefix,
                                                                  "--camera-target-z", parsedValue)) {
                return false;
            }
            optionsOut.cameraTargetZOverrideMeters = parsedValue;
        } else if (argument == "--sun-azimuth" && index + 1 < argumentCount) {
            float parsedValue = 0.0f;
            if (!derivean::render::device::parseStrictFiniteFloat(argumentValues[++index], catalogLogPrefix,
                                                                  "--sun-azimuth", parsedValue)) {
                return false;
            }
            optionsOut.sunAzimuthOverrideDegrees = parsedValue;
        } else if (argument == "--sun-elevation" && index + 1 < argumentCount) {
            float parsedValue = 0.0f;
            if (!derivean::render::device::parseStrictFiniteFloat(argumentValues[++index], catalogLogPrefix,
                                                                  "--sun-elevation", parsedValue)) {
                return false;
            }
            optionsOut.sunElevationOverrideDegrees = parsedValue;
        } else if (argument == "--matter-class" && index + 1 < argumentCount) {
            long parsedClass = 0;
            if (!derivean::render::device::parseStrictSignedLong(argumentValues[++index], catalogLogPrefix,
                                                                 "--matter-class", parsedClass)) {
                return false;
            }
            optionsOut.matterClassOverride = static_cast<std::uint32_t>(std::clamp(parsedClass, 0L, 27L));
        } else {
            std::fprintf(stderr, "[catalog] Unknown or incomplete argument: %s\n", argumentValues[index]);
            return false;
        }
    }
    if (optionsOut.renderAllOutputDirectory && optionsOut.captureOutputFilePath) {
        std::fprintf(stderr, "[catalog] Cannot combine --render-all with --screenshot or --capture.\n");
        return false;
    }
    if (optionsOut.renderAllOutputDirectory && optionsOut.renderAllOutputDirectory->empty()) {
        std::fprintf(stderr, "[catalog] --render-all requires a non-empty output directory path.\n");
        return false;
    }
    if (optionsOut.captureOutputFilePath && optionsOut.captureOutputFilePath->empty()) {
        std::fprintf(stderr, "[catalog] --screenshot / --capture requires a non-empty output PNG path.\n");
        return false;
    }
    return true;
}

} // namespace

int main(int argumentCount, char** argumentValues) {
    const auto processStartClock = std::chrono::steady_clock::now();
    int exitCode = 1;
    try {
        derivean::catalog::CatalogRuntimeOptions options{};
        bool showHelp = false;
        if (!parseCatalogArguments(argumentCount, argumentValues, options, showHelp)) {
            printCatalogUsage();
            return 1;
        }
        if (showHelp) {
            printCatalogUsage();
            return 0;
        }
        derivean::catalog::CatalogApplication application(processStartClock);
        if (options.renderAllOutputDirectory || options.captureOutputFilePath) {
            exitCode = application.runHeadlessCapture(options);
        } else {
            exitCode = application.runInteractive(options);
        }
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[catalog] Fatal exception: %s\n", failure.what());
    }
    SDL_Quit();
    return exitCode;
}
