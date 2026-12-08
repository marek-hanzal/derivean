#include "GpuContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "ui/fn/MeasureFramePreparationAndSubmissionMilliseconds.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL.h>
#include <chrono>
#include <cstdint>
#include <cstdio>

namespace derivean::application::test {

bool verifyHudFrameTiming(const render::device::GraphicsDevice& graphicsDevice) {
    const auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, 1280U, 720U, 1.0f) ||
        !SDL_WaitForGPUIdle(graphicsDevice.deviceHandle())) {
        return false;
    }

    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context != nullptr && context->GetNumDocuments() > 0 ? context->GetDocument(0) : nullptr;
    auto* performanceBadge = document != nullptr ? document->GetElementById("performance-badge") : nullptr;
    if (performanceBadge == nullptr) {
        return false;
    }
    const auto initialText = performanceBadge->GetInnerRML();

    // Inject a host wait with the GPU idle and no command buffer to time.
    constexpr std::uint32_t hostDelayMilliseconds = 25U;
    const auto framePreparationStartTime = std::chrono::steady_clock::now();
    SDL_Delay(hostDelayMilliseconds);
    const double measuredMilliseconds = ui::measureFramePreparationAndSubmissionMilliseconds(framePreparationStartTime);
    const auto report = engine::world::buildFrameDiagnosticReport(
        worldState, {}, 16.0f / 9.0f, 0.5f, 0.5f, 60.0, measuredMilliseconds
    );
    diagnosticHud.updateTelemetry(report);

    char expectedText[64]{};
    std::snprintf(expectedText, sizeof(expectedText), " 60 FPS · CPU + wait %5.2f ms", measuredMilliseconds);
    const auto updatedText = performanceBadge->GetInnerRML();
    const bool matches = initialText == "0 FPS · CPU + wait 0.00 ms" &&
        report.framePreparationAndSubmissionMilliseconds == measuredMilliseconds &&
        measuredMilliseconds >= static_cast<double>(hostDelayMilliseconds) &&
        updatedText == expectedText;
    std::printf(
        "[test-297] Idle GPU, %u ms host delay: measured %.2f ms, HUD '%s' (%s)\n",
        hostDelayMilliseconds, measuredMilliseconds, updatedText.c_str(), matches ? "PASS" : "FAIL"
    );
    return matches;
}

} // namespace derivean::application::test
