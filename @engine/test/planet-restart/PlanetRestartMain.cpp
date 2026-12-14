#include "AdaptiveRestart.hpp"
#include "EventHistory.hpp"
#include "PlanetHistory.hpp"
#include <cstdio>
#include <stdexcept>
#include <string>

int main(int argumentCount, char* arguments[]) try {
    using namespace derivean::engine::test::planetRestart;
    const std::string_view scenario = argumentCount > 1 ? arguments[1] : "";
    if (scenario == "clock-oracle" && argumentCount == 2) {
        checkSkippedPlanetStep();
        std::puts("S09a skipped-step control | step 11 rejected when step 10 was expected PASS");
    } else if (scenario == "planet" && argumentCount == 8) {
        const std::string_view mixing = arguments[7];
        if (mixing != "seeded" && mixing != "quiet") {
            throw std::invalid_argument("Planet restart mixing must be seeded or quiet");
        }
        runPlanet(arguments[2], arguments[3], static_cast<unsigned>(std::stoul(arguments[4])),
                  std::stoull(arguments[5]), arguments[6], mixing == "quiet");
    } else if (scenario == "affine" && argumentCount == 4) {
        runAdaptive(arguments[2], arguments[3]);
    } else if (scenario == "event" && argumentCount == 6) {
        runEvent(arguments[2], arguments[3], arguments[4], arguments[5]);
    } else {
        throw std::invalid_argument("Run this target through @engine/test/planet-restart/verify.py");
    }
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "Planet restart failed | %s\n", failure.what());
    return 1;
}
