#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace derivean::application::test {

bool verifyViscousMomentumInspector(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1280, 720, 1.0f, "ui/viscous-momentum.rml") ||
        !inspector.initializeViscousMomentumPreview()) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (document == nullptr) {
        return false;
    }

    const auto content = [&](const char* identifier) {
        const auto* element = document->GetElementById(identifier);
        return element == nullptr ? Rml::String{} : element->GetInnerRML();
    };
    const auto width = [&](const char* identifier) {
        auto* element = document->GetElementById(identifier);
        return element == nullptr ? -1.0f : element->GetBox().GetSize(Rml::BoxArea::Content).x;
    };
    const auto click = [&](const char* identifier) {
        auto* button = document->GetElementById(identifier);
        if (button == nullptr) {
            return false;
        }
        const auto center = button->GetAbsoluteOffset(Rml::BoxArea::Border) +
            0.5f * button->GetBox().GetSize(Rml::BoxArea::Border);
        const bool consumedDown = inspector.processMouseButtonDown(center.x, center.y, 0);
        const bool consumedUp = inspector.processMouseButtonUp(center.x, center.y, 0);
        context->Update();
        return consumedDown && consumedUp;
    };
    const auto residualIsSmall = [&](const char* identifier) {
        const auto text = content(identifier);
        char* end = nullptr;
        const double value = std::strtod(text.c_str(), &end);
        return end != text.c_str() && std::abs(value) < 1e-19;
    };
    const auto balances = [&] {
        return content("total-fluid-momentum") == "15.000 µN·s" &&
            residualIsSmall("momentum-residual") && residualIsSmall("fluid-energy-residual");
    };
    const auto resetState = [&] {
        return content("momentum-elapsed-time") == "0.0 µs" &&
            content("first-fluid-velocity") == "10.00 cm/s" && content("second-fluid-velocity") == "0.00 cm/s" &&
            content("fluid-kinetic-energy") == "0.750 µJ" && content("fluid-heat-generated") == "0.000 µJ" && balances();
    };

    context->Update();
    const float initialFirstWidth = width("first-fluid-speed-bar");
    const bool starting = resetState() && initialFirstWidth > 100.0f && width("second-fluid-speed-bar") == 0.0f &&
        content("advance-momentum-one-interval") == "+37.5 µs" && content("advance-momentum-three-intervals") == "+112.5 µs" &&
        content("fluid-slab-mass") == "0.15 g" && content("fluid-center-spacing") == "0.50 mm";
    const bool first = click("advance-momentum-one-interval") &&
        content("momentum-elapsed-time") == "37.5 µs" && content("first-fluid-velocity") == "6.84 cm/s" &&
        content("second-fluid-velocity") == "3.16 cm/s" && content("first-fluid-momentum-change") == "-4.741 µN·s" &&
        content("second-fluid-momentum-change") == "+4.741 µN·s" && content("fluid-kinetic-energy") == "0.426 µJ" &&
        content("fluid-heat-generated") == "0.324 µJ" && balances() &&
        width("first-fluid-speed-bar") < initialFirstWidth && width("second-fluid-speed-bar") > 0.0f;
    const bool later = click("advance-momentum-three-intervals") &&
        content("momentum-elapsed-time") == "150.0 µs" && content("first-fluid-velocity") == "5.09 cm/s" &&
        content("second-fluid-velocity") == "4.91 cm/s" && content("fluid-heat-generated") == "0.375 µJ" && balances();
    const bool reset = click("reset-momentum") && resetState() &&
        width("first-fluid-speed-bar") == initialFirstWidth && width("second-fluid-speed-bar") == 0.0f;
    std::printf("[viscous-momentum] Initial %s, paired impulse and heat %s, continued relaxation %s, reset %s.\n",
        starting ? "PASS" : "FAIL", first ? "PASS" : "FAIL", later ? "PASS" : "FAIL", reset ? "PASS" : "FAIL");
    return starting && first && later && reset;
}

} // namespace derivean::application::test
