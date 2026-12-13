#include "SectionReport.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <exception>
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
        checkSectionProjection();
        const bool passed =
            saveSections(measureSections(0.5), arguments[1]) && saveSections(measureSections(0), arguments[2]);
        SDL_Quit();
        return passed ? 0 : 1;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "Section check failed: %s\n", failure.what());
        SDL_Quit();
        return 1;
    }
}
