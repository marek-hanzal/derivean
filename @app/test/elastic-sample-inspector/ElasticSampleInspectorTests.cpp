#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>
#include <cstdlib>

namespace derivean::application::test {

namespace {

bool verifyElasticSampleMode(const render::device::GraphicsDevice& graphicsDevice, ui::ElasticSampleMode mode) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1280, 720, 1.0f, "ui/elastic-sample.rml") ||
        !inspector.initializeElasticSamplePreview(mode)) {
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
    const bool shear = mode == ui::ElasticSampleMode::Shear;
    const auto drawing = [&] {
        const auto* property = specimen->GetLocalProperty(shear ? "transform" : "top");
        return property == nullptr ? Rml::String{} : property->ToString();
    };
    context->Update();
    const auto startingThickness = content("sample-unloaded-thickness");
    const double startingThicknessMillimeters = std::strtod(startingThickness.c_str(), nullptr);
    const float startingHeight = height();
    const auto initialDrawing = drawing();
    const bool initial = startingThicknessMillimeters > 14.00 && startingThicknessMillimeters < 14.02 &&
        content("sample-age") == "At 10 min" && !initialDrawing.empty() && content("sample-displacement") == "0.0000 µm" &&
        (shear ? content("sample-modulus") == "68.60 GPa" && content("sample-force-label") == "Tangential load" :
            content("sample-loaded-thickness") == startingThickness);
    const bool firstLoad = click("apply-reference-load") && content("sample-stress") == "1.00 MPa" &&
        content("sample-displacement") == (shear ? "0.2043 µm" : "0.0819 µm") &&
        (shear ? height() == startingHeight && drawing() != initialDrawing : height() < startingHeight);
    const float firstHeight = height();
    const auto firstDrawing = drawing();
    const bool doubleLoad = click("apply-double-load") && content("sample-stress") == "2.00 MPa" &&
        content("sample-displacement") == (shear ? "0.4085 µm" : "0.1637 µm") &&
        (shear ? height() == startingHeight && drawing() != firstDrawing && content("sample-elastic-energy") == "40.850 µJ" :
            height() < firstHeight);
    const bool unloaded = click("unload-sample") && (shear || content("sample-loaded-thickness") == startingThickness) &&
        content("sample-displacement") == "0.0000 µm" && content("sample-elastic-energy") == "0.000 µJ" &&
        height() == startingHeight && drawing() == initialDrawing;
    std::printf("[elastic-sample] %s: snapshot %s, 100 N %s, 200 N %s, unload %s.\n", shear ? "shear" : "compression",
        initial ? "PASS" : "FAIL", firstLoad ? "PASS" : "FAIL", doubleLoad ? "PASS" : "FAIL", unloaded ? "PASS" : "FAIL");
    return initial && firstLoad && doubleLoad && unloaded;
}

} // namespace

bool verifyElasticSampleInspector(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyElasticSampleMode(graphicsDevice, ui::ElasticSampleMode::Compression);
}

bool verifyElasticShearInspector(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyElasticSampleMode(graphicsDevice, ui::ElasticSampleMode::Shear);
}

} // namespace derivean::application::test
