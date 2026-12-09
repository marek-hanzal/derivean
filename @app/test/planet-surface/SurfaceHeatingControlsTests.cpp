#include "GpuContractTests.hpp"

#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

namespace derivean::application::test {

bool verifySurfaceHeatingControls(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation::postImpact;
    constexpr float pixelDensity = 2.0f;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 2880U, 1800U, pixelDensity, "ui/planet-surface.rml") ||
        !inspector.initializeSurfaceHeatingControls()) return false;
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (!document) return false;

    const auto click = [&](const char* identifier) {
        context->Update();
        auto* button = document->GetElementById(identifier);
        if (!button) return false;
        const auto center = (button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border)) /
            pixelDensity;
        const bool pressed = inspector.processMouseButtonDown(center.x, center.y, 0);
        const bool released = inspector.processMouseButtonUp(center.x, center.y, 0);
        return pressed && released;
    };
    constexpr double hundredDays = 100.0 * 86400.0;
    const auto columns = evaluatePostImpactColumnPair(hundredDays, MantleConvection::Disabled);
    if (!columns || !click("surface-east-conduction") || inspector.takeSurfaceHeatingSelection() != MantleConvection::Disabled) {
        std::fprintf(stderr, "[surface-heating] East supply button failed.\n");
        return false;
    }
    inspector.publishSurfaceHeating({columns->west.surfaceTemperatureKelvin, *columns, MantleConvection::Disabled, 0.0});
    const bool hotAndCold = document->GetElementById("surface-west-temperature")->GetInnerRML() !=
        document->GetElementById("surface-east-temperature")->GetInnerRML();
    const bool resetSelection = click("surface-same-supply") &&
        inspector.takeSurfaceHeatingSelection() == MantleConvection::Enabled && !inspector.takeSurfaceHeatingSelection();
    std::printf("[surface-heating] Clicks and distinct surface readouts: %s\n", hotAndCold && resetSelection ? "PASS" : "FAIL");
    return hotAndCold && resetSelection;
}

} // namespace derivean::application::test
