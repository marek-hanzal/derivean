#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace derivean::application::test {

namespace {

bool verifyFlowDrivenLoad(const auto& click, const auto& content, const auto& drawing, const auto& flowProfile) {
    const auto atRest = [&] {
        return content("sample-displacement") == "0.0000 nm" && content("sample-tangential-force") == "0.000 N" &&
            content("sample-input-power") == "0.000 mW" && content("sample-viscous-heating") == "0.000 mW" &&
            content("sample-elastic-energy") == "0.000 pJ";
    };
    const auto checkPower = [&](const char* power) {
        const auto residual = content("sample-power-residual");
        return content("sample-input-power") == power && content("sample-viscous-heating") == power &&
            !residual.empty() && std::abs(std::strtod(residual.c_str(), nullptr)) < 1e-16;
    };
    const auto startingDrawing = drawing();
    const auto startingProfile = flowProfile();
    const bool initial = !startingDrawing.empty() && !startingProfile.empty() && atRest() &&
        content("sample-fluid-gap") == "1.00 mm" && content("sample-fluid-viscosity") == "10.00 Pa·s";
    const bool first = click("apply-reference-load") && content("sample-setting-value") == "5 cm/s" &&
        content("sample-tangential-force") == "0.050 N" && content("sample-stress") == "500 Pa" &&
        content("sample-displacement") == "0.1021 nm" && content("sample-elastic-energy") == "2.553 pJ" &&
        checkPower("2.500 mW") && drawing() != startingDrawing && flowProfile() != startingProfile;
    const auto firstDrawing = drawing();
    const auto firstProfile = flowProfile();
    const bool faster = click("apply-double-load") && content("sample-setting-value") == "10 cm/s" &&
        content("sample-tangential-force") == "0.100 N" && content("sample-stress") == "1000 Pa" &&
        content("sample-displacement") == "0.2043 nm" && content("sample-elastic-energy") == "10.213 pJ" &&
        checkPower("10.000 mW") && drawing() != firstDrawing && flowProfile() != firstProfile;
    const auto forwardDrawing = drawing();
    const auto forwardProfile = flowProfile();
    const bool reversed = click("reverse-sample-flow") && content("sample-setting-value") == "-10 cm/s" &&
        content("sample-tangential-force") == "-0.100 N" && content("sample-stress") == "-1000 Pa" &&
        content("sample-displacement") == "-0.2043 nm" && content("sample-elastic-energy") == "10.213 pJ" &&
        checkPower("10.000 mW") && drawing() != forwardDrawing && flowProfile() != forwardProfile;
    const bool stopped = click("unload-sample") && atRest() && drawing() == startingDrawing && flowProfile() == startingProfile;
    std::printf("[flow-driven-shear] Snapshot %s, half speed %s, full speed %s, reverse %s, stop %s.\n",
        initial ? "PASS" : "FAIL", first ? "PASS" : "FAIL", faster ? "PASS" : "FAIL", reversed ? "PASS" : "FAIL",
        stopped ? "PASS" : "FAIL");
    return initial && first && faster && reversed && stopped;
}

bool verifyPressureDrivenLoad(const auto& click, const auto& content, const auto& drawing, const auto& barLeft) {
    const auto atRest = [&] {
        return content("sample-displacement") == "0.0000 nm" && content("sample-volume-flow") == "0.0000 mL/s" &&
            content("sample-input-power") == "0.000 mW" && content("sample-viscous-heating") == "0.000 mW";
    };
    const auto checkBalances = [&](const char* pressure, const char* drag, const char* power) {
        const auto residualMatches = [&](const char* identifier) {
            const auto text = content(identifier);
            char* end = nullptr;
            const double value = std::strtod(text.c_str(), &end);
            return end != text.c_str() && std::abs(value) < 1e-14;
        };
        return content("sample-pressure-force") == pressure && content("sample-wall-drag") == drag &&
            content("sample-input-power") == power && content("sample-viscous-heating") == power &&
            residualMatches("sample-force-residual") && residualMatches("sample-power-residual");
    };
    const auto startingDrawing = drawing();
    const auto startingBarLeft = barLeft();
    const bool initial = atRest() && !startingDrawing.empty() && !startingBarLeft.empty() &&
        content("sample-gravity") == "6.27 m/s²" && content("sample-fluid-density") == "3000 kg/m³";
    const bool first = click("apply-reference-load") && content("sample-setting-value") == "0.50 m" &&
        content("sample-pressure-drop") == "9.405 kPa" && content("sample-volume-flow") == "0.0784 mL/s" &&
        content("sample-displacement") == "0.0960 nm" && checkBalances("+0.0940 N", "-0.0940 N", "0.737 mW");
    const auto firstDrawing = drawing();
    const bool forward = click("apply-double-load") && content("sample-setting-value") == "1.00 m" &&
        content("sample-pressure-drop") == "18.809 kPa" && content("sample-volume-flow") == "0.1567 mL/s" &&
        content("sample-displacement") == "0.1921 nm" && drawing() != firstDrawing &&
        checkBalances("+0.1881 N", "-0.1881 N", "2.948 mW");
    const auto forwardDrawing = drawing();
    const bool reverse = click("reverse-sample-flow") && content("sample-setting-value") == "-1.00 m" &&
        content("sample-pressure-drop") == "-18.809 kPa" && content("sample-volume-flow") == "-0.1567 mL/s" &&
        content("sample-displacement") == "-0.1921 nm" && drawing() != forwardDrawing && barLeft() != startingBarLeft &&
        checkBalances("-0.1881 N", "+0.1881 N", "2.948 mW");
    const bool equal = click("unload-sample") && atRest() && drawing() == startingDrawing && barLeft() == startingBarLeft;
    std::printf("[pressure-driven-shear] Snapshot %s, half head %s, full head %s, reverse %s, equal levels %s.\n",
        initial ? "PASS" : "FAIL", first ? "PASS" : "FAIL", forward ? "PASS" : "FAIL", reverse ? "PASS" : "FAIL",
        equal ? "PASS" : "FAIL");
    return initial && first && forward && reverse && equal;
}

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
    const bool shear = mode != ui::ElasticSampleMode::Compression;
    const auto drawing = [&] {
        const auto* property = specimen->GetLocalProperty(shear ? "transform" : "top");
        return property == nullptr ? Rml::String{} : property->ToString();
    };
    context->Update();
    if (mode == ui::ElasticSampleMode::FlowDrivenShear) {
        const auto flowProfile = [&] {
            auto* profile = document->GetElementById("sample-fluid-profile");
            const auto* transform = profile == nullptr ? nullptr : profile->GetLocalProperty("transform");
            return transform == nullptr ? Rml::String{} : transform->ToString();
        };
        return verifyFlowDrivenLoad(click, content, drawing, flowProfile);
    }
    if (mode == ui::ElasticSampleMode::PressureDrivenShear) {
        const auto barLeft = [&] {
            auto* profile = document->GetElementById("sample-pressure-profile-center");
            const auto* position = profile == nullptr ? nullptr : profile->GetLocalProperty("left");
            return position == nullptr ? Rml::String{} : position->ToString();
        };
        return verifyPressureDrivenLoad(click, content, drawing, barLeft);
    }
    const auto startingThickness = content("sample-unloaded-thickness");
    const double startingThicknessMillimeters = std::strtod(startingThickness.c_str(), nullptr);
    const float startingHeight = height();
    const auto initialDrawing = drawing();
    const bool initial = startingThicknessMillimeters > 14.00 && startingThicknessMillimeters < 14.02 &&
        content("sample-age") == "At 10 min" && !initialDrawing.empty() && content("sample-displacement") == "0.0000 µm" &&
        (shear ? content("sample-modulus") == "68.60 GPa" && content("sample-setting-label") == "Tangential load" :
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

bool verifyFlowDrivenShearInspector(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyElasticSampleMode(graphicsDevice, ui::ElasticSampleMode::FlowDrivenShear);
}

bool verifyPressureDrivenShearInspector(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyElasticSampleMode(graphicsDevice, ui::ElasticSampleMode::PressureDrivenShear);
}

} // namespace derivean::application::test
