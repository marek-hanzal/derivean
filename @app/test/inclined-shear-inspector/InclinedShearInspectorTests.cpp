#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace derivean::application::test {

bool verifyInclinedShearInspector(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1280, 720, 1.0f, "ui/inclined-shear.rml") ||
        !inspector.initializeInclinedShearPreview()) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (document == nullptr) {
        return false;
    }
    auto* specimen = document->GetElementById("sample-specimen");
    auto* release = document->GetElementById("release-inclined-load");
    auto* catcher = document->GetElementById("catch-inclined-load");
    auto* mass = document->GetElementById("inclined-shear-loading-mass");
    if (specimen == nullptr || release == nullptr || catcher == nullptr || mass == nullptr) {
        return false;
    }

    const auto content = [&](const char* identifier) {
        const auto* element = document->GetElementById(identifier);
        return element == nullptr ? Rml::String{} : element->GetInnerRML();
    };
    const auto number = [&](const char* identifier) {
        const auto text = content(identifier);
        char* end = nullptr;
        const double value = std::strtod(text.c_str(), &end);
        return end != text.c_str() ? value : std::numeric_limits<double>::quiet_NaN();
    };
    const auto drawing = [&] {
        const auto* property = specimen->GetLocalProperty("transform");
        return property == nullptr ? Rml::String{} : property->ToString();
    };
    const auto click = [&](const char* identifier) {
        auto* button = document->GetElementById(identifier);
        if (button == nullptr || button->HasAttribute("disabled")) {
            return false;
        }
        const auto center = button->GetAbsoluteOffset(Rml::BoxArea::Border) +
            0.5f * button->GetBox().GetSize(Rml::BoxArea::Border);
        const bool consumedDown = inspector.processMouseButtonDown(center.x, center.y, 0);
        const bool consumedUp = inspector.processMouseButtonUp(center.x, center.y, 0);
        context->Update();
        return consumedDown && consumedUp;
    };
    const auto balanced = [&] { return std::abs(number("inclined-shear-energy-residual")) < 1e-14; };
    const auto near = [](double actual, double expected) { return std::abs(actual - expected) < 0.002; };
    const auto unloaded = [&] {
        return content("inclined-shear-phase") == "Unloaded" &&
            number("inclined-shear-speed") == 0.0 && number("inclined-shear-kinetic-energy") == 0.0 &&
            number("inclined-shear-reaction") == 0.0 && number("inclined-shear-elastic-energy") == 0.0 &&
            mass->IsClassSet("is-removed") && catcher->HasAttribute("disabled") && balanced();
    };

    context->Update();
    auto* layout = document->GetElementById("inclined-shear-drawing");
    if (layout == nullptr) {
        return false;
    }
    const auto drawingSize = layout->GetBox().GetSize(Rml::BoxArea::Content);
    const auto specimenSize = specimen->GetBox().GetSize(Rml::BoxArea::Content);
    const bool drawingFits = drawingSize.x > 190.0f && drawingSize.x < 198.0f &&
        specimenSize.x > 80.0f && specimenSize.x < 100.0f &&
        specimenSize.y > 120.0f && specimenSize.y < 130.0f;
    const auto initialDrawing = drawing();
    const bool starting = drawingFits && !initialDrawing.empty() && content("inclined-shear-slope") == "30°" &&
        content("inclined-shear-phase") == "Held" && content("inclined-shear-yield-force") == "4.619 kN" &&
        content("inclined-shear-gravity-force") == "1.155 kN" && !release->HasAttribute("disabled") &&
        catcher->HasAttribute("disabled") && balanced();
    const bool light = click("release-inclined-load") && content("inclined-shear-phase") == "Moving" &&
        near(number("inclined-shear-height-drop"), 1.179) && number("inclined-shear-kinetic-energy") > 0.0 &&
        number("inclined-shear-plastic-work") == 0.0 && drawing() != initialDrawing && balanced() &&
        click("catch-inclined-load") && unloaded() && number("inclined-shear-height-drop") == 0.0 &&
        number("inclined-shear-returned-work") == number("inclined-shear-gravity-work") && drawing() == initialDrawing;
    const bool heavy = click("select-inclined-heavy-load") && content("inclined-shear-gravity-force") == "9.238 kN" &&
        click("release-inclined-load") && near(number("inclined-shear-height-drop"), 9.641) &&
        content("inclined-shear-reaction") == "4.619 kN" &&
        number("inclined-shear-speed") > 0.0 && drawing() != initialDrawing && balanced();
    const auto loadedDrawing = drawing();
    const double permanentWork = number("inclined-shear-plastic-work");
    const bool heavyUnload = click("catch-inclined-load") && unloaded() &&
        near(number("inclined-shear-height-drop"), 4.924) && permanentWork > 45.0 &&
        number("inclined-shear-plastic-work") == permanentWork && number("inclined-shear-returned-work") > 130.0 &&
        drawing() != initialDrawing && drawing() != loadedDrawing;
    const bool reset = click("reset-inclined-shear") && content("inclined-shear-phase") == "Held" &&
        !mass->IsClassSet("is-removed") && !release->HasAttribute("disabled") && catcher->HasAttribute("disabled") &&
        number("inclined-shear-height-drop") == 0.0 && drawing() == initialDrawing && balanced();
    std::printf("[inclined-shear] Initial %s, light release and capture %s, heavy release %s, permanent height drop %s, reset %s.\n",
        starting ? "PASS" : "FAIL", light ? "PASS" : "FAIL", heavy ? "PASS" : "FAIL",
        heavyUnload ? "PASS" : "FAIL", reset ? "PASS" : "FAIL");
    return starting && light && heavy && heavyUnload && reset;
}

} // namespace derivean::application::test
