#include "GravityReport.hpp"
#include "SectionReport.hpp"
#include "ThermalViews.hpp"
#include "hydrostatic/Report.hpp"
#include "initial-planet/Report.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <string_view>

int main(int count, char** arguments) {
    using namespace derivean::application::test;
    try {
        if (count == 2 && std::string_view(arguments[1]) == "--measure") {
            measureIndex();
            return 0;
        }
        if (count != 3 || !SDL_Init(SDL_INIT_VIDEO)) {
            std::fprintf(stderr, "Expected two PNG destinations and video support. %s\n", SDL_GetError());
            return 1;
        }
        const std::string_view mode(arguments[1]);
        if (mode == "--initial" || mode == "--initial-refined") {
            const bool saved = saveInitialPlanetReport(arguments[2], mode == "--initial" ? 1 : 2);
            SDL_Quit();
            return saved ? 0 : 1;
        }
        if (mode == "--hydrostatic-refined") {
            const bool saved = saveHydrostaticReport(arguments[2], 2);
            SDL_Quit();
            return saved ? 0 : 1;
        }
        checkSectionProjection();
        checkThermalProjection();
        const auto layers = buildSeparatedLayers();
        const auto section = measureSections(layers, 0.5);
        const auto evidence = checkLayerGraph(layers, section.layers);
        const auto graphPath = std::filesystem::path(arguments[1]).replace_extension("graph.png").string();
        const auto executionPath = std::filesystem::path(arguments[1]).replace_extension("execution.png").string();
        const auto thermalPath = std::filesystem::path(arguments[1]).replace_extension("thermal.png").string();
        const auto gravityPath = std::filesystem::path(arguments[1]).replace_extension("gravity.png").string();
        const auto hydrostaticPath = std::filesystem::path(arguments[1]).replace_extension("hydrostatic.png").string();
        const bool passed = saveSections(section, arguments[1]) &&
                            saveSections(measureSections(layers, 0), arguments[2]) &&
                            saveSections(section, graphPath.c_str(), &evidence) &&
                            saveExecutionSection(executionPath.c_str()) && saveThermalCycle(thermalPath.c_str()) &&
                            saveGravityCycle(gravityPath.c_str()) && saveHydrostaticReport(hydrostaticPath.c_str(), 1);
        SDL_Quit();
        return passed ? 0 : 1;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "Section check failed: %s\n", failure.what());
        SDL_Quit();
        return 1;
    }
}
