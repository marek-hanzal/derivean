#include "mcp/service/McpSession.hpp"
#include "planet-session/fn/PlanetInputs.hpp"
#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-surface/fn/RunPlanetSurface.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <string_view>

static int runApplication(int argumentCount, char** argumentValues) {
    bool enableMcp = false;
    bool headless = false;
    derivean::simulation::planet::CheckpointOptions checkpoint;
    bool capacityProvided = false;
    bool seedProvided = false;
    bool resolutionProvided = false;
    derivean::simulation::planet::PlanetConfiguration configuration{};
    auto launchMode = derivean::application::PlanetLaunchMode::Player;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        const std::string_view option = argumentValues[argumentIndex];
        if ((option == "--load-checkpoint" || option == "--save-checkpoint") && argumentIndex + 1 < argumentCount) {
            auto& destination = option == "--load-checkpoint" ? checkpoint.load : checkpoint.save;
            const std::string_view value = argumentValues[++argumentIndex];
            if (!destination.empty() || value.empty() || value.starts_with("--")) {
                std::fprintf(stderr, "Expected a single checkpoint path.\n");
                return 1;
            }
            destination = std::filesystem::path(value);
        } else if (option == "--resident-blocks" && !capacityProvided && argumentIndex + 1 < argumentCount) {
            const auto blocks = derivean::application::parsePlanetInput(argumentValues[++argumentIndex]);
            if (!blocks || !*blocks) {
                std::fprintf(stderr, "Expected a positive checkpoint cache size.\n");
                return 1;
            }
            capacityProvided = true;
            checkpoint.residentBlocks = *blocks;
        } else if (option == "--mcp" && !enableMcp) {
            enableMcp = true;
        } else if (option == "--headless" && !headless) {
            headless = true;
        } else if (((option == "--seed" && !seedProvided) || (option == "--cells" && !resolutionProvided)) &&
                   argumentIndex + 1 < argumentCount) {
            const auto value = derivean::application::parsePlanetInput(argumentValues[++argumentIndex]);
            if (!value) {
                std::fprintf(stderr, "Expected an unsigned decimal integer.\n");
                return 1;
            }
            if (option == "--seed") {
                configuration.seed = *value;
                seedProvided = true;
            } else {
                const auto panelWidth = derivean::world::panelWidthForCellCount(*value);
                if (!panelWidth) {
                    std::fprintf(stderr, "Expected 2646 or 10584 cells.\n");
                    return 1;
                }
                configuration.panelWidth = *panelWidth;
                resolutionProvided = true;
            }
        } else if (option == "--generation-inspector" &&
                   launchMode == derivean::application::PlanetLaunchMode::Player) {
            launchMode = derivean::application::PlanetLaunchMode::GenerationInspector;
        } else {
            std::fprintf(stderr,
                         "Usage: derivean [--seed N] [--cells 2646|10584] [--generation-inspector] [--load-checkpoint "
                         "PATH] [--resident-blocks N] [--mcp [--headless] [--save-checkpoint PATH]]\n");
            return 1;
        }
    }
    if ((!checkpoint.load.empty() && (seedProvided || resolutionProvided)) ||
        (capacityProvided && checkpoint.load.empty() && checkpoint.save.empty()) ||
        (!checkpoint.save.empty() && !enableMcp)) {
        std::fprintf(stderr, "Checkpoints supply seed and resolution. Saving requires --mcp.\n");
        return 1;
    }
    if (headless && !enableMcp) {
        std::fprintf(stderr, "[application] --headless requires --mcp. Use --mcp --headless.\n");
        return 1;
    }
    derivean::application::McpSession mcp;
    if (enableMcp && !mcp.open()) {
        std::fprintf(stderr, "[mcp] Could not open a private local socket.\n");
        return 1;
    }
    if (headless) {
#ifdef __APPLE__
        SDL_SetHint(SDL_HINT_MAC_BACKGROUND_APP, "1");
#endif
        return derivean::application::runPlanetSurface(nullptr, launchMode, &mcp, configuration, checkpoint);
    }
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[application] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    SDL_Window* mainWindow =
        SDL_CreateWindow("DeRivean", 1440, 900, SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY);
    if (mainWindow == nullptr) {
        std::fprintf(stderr, "[application] SDL_CreateWindow failed: %s\n", SDL_GetError());
        return 1;
    }
    const int exitCode = derivean::application::runPlanetSurface(mainWindow, launchMode, enableMcp ? &mcp : nullptr,
                                                                 configuration, checkpoint);
    SDL_DestroyWindow(mainWindow);
    return exitCode;
}

int main(int argumentCount, char** argumentValues) {
    int result = 1;
    try {
        result = runApplication(argumentCount, argumentValues);
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[application] %s\n", failure.what());
    }
    SDL_Quit();
    return result;
}
