#include "application/service/SandboxApplication.hpp"
#include "device/fn/ParseCommandLineNumber.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "scene/schema/SandboxRuntimeOptions.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <exception>
#include <string>
#include <string_view>

namespace {

constexpr const char* sandboxLogPrefix = "[sandbox]";

void printSandboxUsage() {
    std::fprintf(stdout, "Usage: derivean-sandbox [options]\n"
                         "  --scene <id>           Start directly on the named showcase island\n"
                         "  --checklist <id>       Start directly on the named QA Checklist composite scene\n"
                         "  --seed <uint64>        Deterministic Sandbox planet seed (default: 597)\n"
                         "  --refinements <1..6>   Spherical Voronoi subdivision level (default: 6)\n"
                         "  --mcp                  Enable local private-socket MCP server\n"
                         "  --headless             Run without a desktop window (requires --mcp)\n"
                         "  --no-ui                Hide scene drawer and HUD overlays\n"
                         "  --width <pixels>       Viewport width in pixels (default: 1440)\n"
                         "  --height <pixels>      Viewport height in pixels (default: 900)\n"
                         "  --help                 Print this usage summary\n");
}

[[nodiscard]] bool parseSandboxArguments(int argumentCount, char** argumentValues,
                                         derivean::sandbox::SandboxRuntimeOptions& optionsOut, bool& showHelpOut) {
    for (int index = 1; index < argumentCount; ++index) {
        const std::string_view argument = argumentValues[index];
        if (argument == "--help" || argument == "-h") {
            showHelpOut = true;
            return true;
        }
        if (argument == "--mcp") {
            optionsOut.enableMcp = true;
        } else if (argument == "--headless") {
            optionsOut.headless = true;
        } else if (argument == "--no-ui") {
            optionsOut.hideUserInterface = true;
        } else if (argument == "--scene" && index + 1 < argumentCount) {
            optionsOut.initialSceneIdentifier = std::string(argumentValues[++index]);
        } else if (argument == "--checklist" && index + 1 < argumentCount) {
            optionsOut.initialChecklistIdentifier = std::string(argumentValues[++index]);
        } else if (argument == "--seed" && index + 1 < argumentCount) {
            std::uint64_t parsedSeed = 0U;
            if (!derivean::render::device::parseStrictUnsignedInteger64(argumentValues[++index], sandboxLogPrefix,
                                                                        "--seed", parsedSeed)) {
                return false;
            }
            optionsOut.seed = parsedSeed;
        } else if (argument == "--refinements" && index + 1 < argumentCount) {
            long parsedLevel = 0;
            if (!derivean::render::device::parseStrictSignedLong(argumentValues[++index], sandboxLogPrefix,
                                                                 "--refinements", parsedLevel)) {
                return false;
            }
            const auto minimumLevel = static_cast<long>(derivean::engine::planetRun::minimumSubdivisionLevel());
            const auto maximumLevel = static_cast<long>(derivean::engine::planetRun::maximumSubdivisionLevel());
            optionsOut.surfaceRefinements = static_cast<unsigned>(std::clamp(parsedLevel, minimumLevel, maximumLevel));
        } else if (argument == "--width" && index + 1 < argumentCount) {
            if (!derivean::render::device::parseClampedViewportDimension(
                    argumentValues[++index], sandboxLogPrefix, "--width", 320L, optionsOut.viewportWidthPixels)) {
                return false;
            }
        } else if (argument == "--height" && index + 1 < argumentCount) {
            if (!derivean::render::device::parseClampedViewportDimension(
                    argumentValues[++index], sandboxLogPrefix, "--height", 240L, optionsOut.viewportHeightPixels)) {
                return false;
            }
        } else {
            std::fprintf(stderr, "[sandbox] Unknown or incomplete argument: %s\n", argumentValues[index]);
            return false;
        }
    }
    if (optionsOut.headless && !optionsOut.enableMcp) {
        std::fprintf(stderr, "[sandbox] --headless requires --mcp. Use --headless --mcp.\n");
        return false;
    }
    return true;
}

} // namespace

int main(int argumentCount, char** argumentValues) {
    const auto processStartClock = std::chrono::steady_clock::now();
    int exitCode = 1;
    try {
        derivean::sandbox::SandboxRuntimeOptions options{};
        bool showHelp = false;
        if (!parseSandboxArguments(argumentCount, argumentValues, options, showHelp)) {
            printSandboxUsage();
            return 1;
        }
        if (showHelp) {
            printSandboxUsage();
            return 0;
        }
        if (options.headless) {
#ifdef __APPLE__
            SDL_SetHint(SDL_HINT_MAC_BACKGROUND_APP, "1");
#endif
        }
        derivean::sandbox::SandboxApplication application(processStartClock);
        exitCode = application.run(options);
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[sandbox] Fatal exception: %s\n", failure.what());
    }
    SDL_Quit();
    return exitCode;
}
