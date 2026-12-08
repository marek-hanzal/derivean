#include "AblationExperimentRunner.hpp"
#include "diagnostics/live/RunLiveDiagnostics.hpp"
#include "diagnostics/option/ParseDiagnosticsOptions.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>

namespace {

int runDiagnostics(const derivean::application::tool::DiagnosticsOptions& options) {
    using namespace derivean::application::tool;

    derivean::render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(nullptr)) {
        std::fprintf(stderr, "[diagnostics] GraphicsDevice headless initialization failed.\n");
        return 1;
    }


    if (options.runAblationExperiment) {
        const double experimentDurationYears = (options.durationYears >= 0.0) ? options.durationYears : 2000.0;
        const bool experimentPassed = runBuiltInAblationExperimentSuite(
            graphicsDevice,
            options.randomSeed,
            options.targetCellSpacingKilometers,
            options.lloydRelaxationIterations,
            experimentDurationYears,
            options.toggleOverrides
        );
        return experimentPassed ? 0 : 1;
    }

    if (options.durationYears >= 0.0) {
        AblationExperimentSummary summary{};
        const bool runSucceeded = runSingleGeologicalExperimentArm(
            graphicsDevice,
            options.toggleOverrides.empty() ? "SingleGeologicalRun" : "ToggledGeologicalRun",
            options.randomSeed,
            options.targetCellSpacingKilometers,
            options.lloydRelaxationIterations,
            options.durationYears,
            options.toggleOverrides,
            summary
        );
        if (runSucceeded) {
            printAblationExperimentSummary(summary);
        }
        const bool durationCompleted =
            runSucceeded && verifyAblationSummaryDurationCompleted(summary);
        const bool conservationHealthy =
            runSucceeded && verifyAblationSummaryConservationHealthy(summary);
        if (runSucceeded && !durationCompleted) {
            std::fprintf(
                stderr,
                "[diagnostics] FAILED duration completion gate: elapsed=%.6f y, requested=%.6f y, remainder=%.6f y\n",
                summary.elapsedDurationYears,
                summary.requestedDurationYears,
                summary.unexecutedRemainderYears
            );
        }
        if (runSucceeded && !conservationHealthy) {
            std::fprintf(stderr, "[diagnostics] FAILED conservation gate on geological run.\n");
        }
        return (durationCompleted && conservationHealthy) ? 0 : 1;
    }

    return runLiveDiagnostics(graphicsDevice, options) ? 0 : 1;
}

} // namespace

int main(int argumentCount, char** argumentValues) {
    const auto options = derivean::application::tool::parseDiagnosticsOptions(argumentCount, argumentValues);
    if (!options) {
        return 1;
    }
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[diagnostics] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    const int exitCode = runDiagnostics(*options);
    SDL_Quit();
    return exitCode;
}
