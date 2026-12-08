#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>
#include <cstdlib>

namespace derivean::application::test {

bool verifyElasticSampleInspector(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1280, 720, 1.0f, "ui/elastic-sample.rml") ||
        !inspector.initializeElasticSamplePreview()) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    auto* specimen = document == nullptr ? nullptr : document->GetElementById("sample-specimen");
    if (specimen == nullptr) {
        return false;
    }
    const auto content = [&](const char* identifier) {
        const auto* element = document->GetElementById(identifier);
        return element == nullptr ? Rml::String{} : element->GetInnerRML();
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
        return consumedDown && consumedUp && button->IsClassSet("is-active");
    };
    const auto height = [&] { return specimen->GetBox().GetSize(Rml::BoxArea::Border).y; };
    context->Update();
    const auto startingThickness = content("sample-unloaded-thickness");
    const double startingThicknessMillimeters = std::strtod(startingThickness.c_str(), nullptr);
    const float startingHeight = height();
    const bool initial = startingThicknessMillimeters > 14.00 && startingThicknessMillimeters < 14.02 &&
        content("sample-age") == "At 10 min" &&
        content("sample-loaded-thickness") == startingThickness && content("sample-shortening") == "0.0000 µm";
    const bool firstLoad = click("apply-reference-load") && content("sample-compressive-stress") == "1.00 MPa" &&
        content("sample-shortening") == "0.0819 µm" && height() < startingHeight;
    const float firstHeight = height();
    const bool doubleLoad = click("apply-double-load") && content("sample-compressive-stress") == "2.00 MPa" &&
        content("sample-shortening") == "0.1637 µm" && height() < firstHeight;
    const bool unloaded = click("unload-sample") && content("sample-loaded-thickness") == startingThickness &&
        content("sample-shortening") == "0.0000 µm" && content("sample-elastic-energy") == "0.000 µJ" &&
        height() == startingHeight;
    std::printf("[elastic-sample] Snapshot %s, 100 N %s, 200 N %s, unload %s.\n",
        initial ? "PASS" : "FAIL", firstLoad ? "PASS" : "FAIL", doubleLoad ? "PASS" : "FAIL", unloaded ? "PASS" : "FAIL");
    return initial && firstLoad && doubleLoad && unloaded;
}

} // namespace derivean::application::test
