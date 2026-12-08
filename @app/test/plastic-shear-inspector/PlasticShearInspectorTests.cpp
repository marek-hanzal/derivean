#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace derivean::application::test {

bool verifyPlasticShearInspector(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1280, 720, 1.0f, "ui/plastic-shear.rml") ||
        !inspector.initializePlasticShearPreview()) {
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
    const auto number = [&](const char* identifier) {
        const auto text = content(identifier);
        char* end = nullptr;
        const double value = std::strtod(text.c_str(), &end);
        return end != text.c_str() ? value : std::numeric_limits<double>::quiet_NaN();
    };
    const auto drawing = [&] {
        auto* specimen = document->GetElementById("sample-specimen");
        const auto* property = specimen == nullptr ? nullptr : specimen->GetLocalProperty("transform");
        return property == nullptr ? Rml::String{} : property->ToString();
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
    const auto balanced = [&] {
        return std::abs(number("plastic-shear-work-residual")) < 1e-14;
    };
    const auto atRest = [&] {
        return number("plastic-shear-force") == 0.0 && number("plastic-shear-elastic-displacement") == 0.0 &&
            number("plastic-shear-elastic-energy") == 0.0;
    };

    context->Update();
    auto* balanceCard = document->GetElementById("plastic-shear-balance-card");
    auto* referenceCard = document->GetElementById("plastic-shear-reference-card");
    if (balanceCard == nullptr || referenceCard == nullptr) {
        return false;
    }
    const float balanceHeight = balanceCard->GetBox().GetSize(Rml::BoxArea::Border).y;
    const bool cardsStack = balanceHeight > 90.0f && referenceCard->GetAbsoluteOffset(Rml::BoxArea::Border).y >
        balanceCard->GetAbsoluteOffset(Rml::BoxArea::Border).y + balanceHeight;
    const auto initialDrawing = drawing();
    const double yieldDisplacement = number("plastic-shear-yield-displacement");
    const auto fresh = [&] {
        return atRest() && number("plastic-shear-permanent-displacement") == 0.0 &&
            number("plastic-shear-irreversible-work") == 0.0 && balanced() && drawing() == initialDrawing;
    };
    const bool starting = cardsStack && !initialDrawing.empty() && yieldDisplacement > 9.4 && yieldDisplacement < 9.5 && fresh() &&
        content("plastic-shear-lab-stress") == "80 MPa" && content("plastic-shear-limit") == "46.19 MPa" &&
        content("plastic-shear-lab-temperature") == "1000 °C" && content("plastic-shear-lab-pressure") == "300 MPa";
    const bool below = click("apply-half-yield-displacement") &&
        std::abs(number("plastic-shear-total-displacement") - 0.5 * yieldDisplacement) < 0.001 &&
        number("plastic-shear-force") > 2.30 && number("plastic-shear-force") < 2.32 &&
        number("plastic-shear-permanent-displacement") == 0.0 &&
        number("plastic-shear-irreversible-work") == 0.0 && balanced() && drawing() != initialDrawing;
    const bool elasticUnload = click("unload-plastic-shear") && fresh();
    const bool above = click("apply-double-yield-displacement") &&
        std::abs(number("plastic-shear-total-displacement") - 2.0 * yieldDisplacement) < 0.002 &&
        std::abs(number("plastic-shear-elastic-displacement") - yieldDisplacement) < 0.001 &&
        std::abs(number("plastic-shear-permanent-displacement") - yieldDisplacement) < 0.001 &&
        content("plastic-shear-force") == "4.619 kN" && balanced() && drawing() != initialDrawing;
    const auto loadedDrawing = drawing();
    const double plasticWork = number("plastic-shear-irreversible-work");
    const bool plasticUnload = click("unload-plastic-shear") && atRest() &&
        std::abs(number("plastic-shear-total-displacement") - yieldDisplacement) < 0.001 &&
        std::abs(number("plastic-shear-permanent-displacement") - yieldDisplacement) < 0.001 &&
        plasticWork > 43.0 && plasticWork < 44.0 && number("plastic-shear-irreversible-work") == plasticWork &&
        number("plastic-shear-boundary-work") == plasticWork && balanced() &&
        drawing() != initialDrawing && drawing() != loadedDrawing;
    const bool reset = click("reset-plastic-shear") && fresh();
    std::printf("[plastic-shear] Initial %s, below yield %s, elastic unload %s, beyond yield %s, permanent offset %s, reset %s.\n",
        starting ? "PASS" : "FAIL", below ? "PASS" : "FAIL", elasticUnload ? "PASS" : "FAIL",
        above ? "PASS" : "FAIL", plasticUnload ? "PASS" : "FAIL", reset ? "PASS" : "FAIL");
    return starting && below && elasticUnload && above && plasticUnload && reset;
}

} // namespace derivean::application::test
