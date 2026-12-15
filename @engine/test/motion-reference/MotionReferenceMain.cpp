#include "Evolution.hpp"
#include "Predict.hpp"
#include "PressureResolution.hpp"
#include <chrono>
#include <cstdio>
#include <string_view>

namespace derivean::engine::test::motionReference {
void run(std::string_view selected) {
    require(selected == "all" || selected == "200" || selected == "800", "choose 200 or 800 or all");
    checkPressureResolution();
    checkPressureBodies();
    WorkQueue workers{2};
    const auto reference = checkRadialConvergence();
    for (const auto refinement : {0U, 1U}) {
        const auto count = 200U << (2 * refinement);
        if (selected == "all" || selected == std::to_string(count)) {
            const auto start = std::chrono::steady_clock::now();
            const auto predictions = predict(refinement, reference, workers);
            const auto duration = std::chrono::duration<double>(std::chrono::steady_clock::now() - start);
            std::println("predictions={} volumes={} wall-s={:.9g}", predictions.size(), count, duration.count());
            checkEvolution(predictions);
        }
    }
}
} // namespace derivean::engine::test::motionReference

int main(int count, char** arguments) try {
    derivean::engine::test::require(count <= 2, "usage: derivean-motion-reference-tests [200|800|all]");
    derivean::engine::test::motionReference::run(count == 2 ? arguments[1] : "all");
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "Motion reference failed | %s\n", failure.what());
    return 1;
}
