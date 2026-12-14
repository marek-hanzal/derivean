#include "GravityReport.hpp"
#include "SectionReport.hpp"
#include "ThermalViews.hpp"
#include "hydrostatic/Report.hpp"
#include "initial-planet/Report.hpp"
#include "seeded-planet/Report.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <stdexcept>
#include <string_view>

int main(int count, char** arguments) {
    using namespace derivean::application::test;
    try {
        if (count == 2 && std::string_view(arguments[1]) == "--measure") {
            measureIndex();
            return 0;
        }
        const std::string_view mode = count > 1 ? arguments[1] : "";
        const bool initial = mode == "--initial" || mode == "--initial-refined";
        std::optional<double> originalMassFactor;
        if (initial && count == 5 && std::string_view(arguments[3]) == "--mass-factor") {
            const std::string_view value(arguments[4]);
            double factor{};
            const auto [end, error] = std::from_chars(value.data(), value.data() + value.size(), factor);
            if (error != std::errc{} || end != value.data() + value.size() || !std::isfinite(factor) || factor <= 0) {
                throw std::invalid_argument("Expected a finite positive factor of the original S07 mass");
            }
            originalMassFactor = factor;
        } else if (count != 3) {
            throw std::invalid_argument("Expected two PNG paths, --seeded[-refined] FILE.png or --initial[-refined] "
                                        "FILE.png [--mass-factor NUMBER]");
        }
        if (!SDL_Init(SDL_INIT_VIDEO)) {
            throw std::runtime_error(SDL_GetError());
        }
        if (mode == "--seeded" || mode == "--seeded-refined") {
            const bool saved = saveSeededPlanetReport(arguments[2], mode == "--seeded" ? 1 : 2);
            SDL_Quit();
            return saved ? 0 : 1;
        }
        if (initial) {
            const bool saved = saveInitialPlanetReport(arguments[2], mode == "--initial" ? 1 : 2, originalMassFactor);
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
