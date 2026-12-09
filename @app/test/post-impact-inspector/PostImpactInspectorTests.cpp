#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

bool verifyPostImpactInspector(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 2560U, 1440U, 2.0f, "ui/post-impact-state.rml") ||
        !inspector.publishPostImpactState()) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (document == nullptr) {
        return false;
    }
    context->Update();
    const auto content = [&](const char* identifier) {
        const auto* element = document->GetElementById(identifier);
        return element == nullptr ? Rml::String{} : element->GetInnerRML();
    };
    const bool passed = content("post-impact-surface-temperature") == "4000 K" &&
        content("post-impact-middle-mantle-temperature") == "5386 K" &&
        content("post-impact-core-boundary-temperature") == "6543 K" &&
        content("post-impact-center-temperature") == "8794 K" &&
        content("post-impact-center-pressure") == "328.1 GPa" &&
        content("post-impact-core-radius") == "3480 km" && content("post-impact-core-melt") == "100%" &&
        content("post-impact-mantle-melt") == "100%" && content("post-impact-mantle-metal") == "0%";
    std::printf("[post-impact] Native initial temperature, pressure and materials %s.\n", passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
