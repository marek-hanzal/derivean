#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace derivean::application::test {

bool verifyConnectedColumnInspector(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1280, 720, 1.0f, "ui/connected-columns.rml") ||
        !inspector.initializeConnectedColumnPreview()) {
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
    const auto liquidHeight = [&](const char* identifier) {
        auto* element = document->GetElementById(identifier);
        return element == nullptr ? -1.0f : element->GetBox().GetSize(Rml::BoxArea::Content).y;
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
        return content("column-total-mass") == "6.300 g" && std::abs(number("column-energy-drift")) < 1e-18 &&
            std::abs(number("column-mass-drift")) < 1e-17;
    };
    const auto heights = [&](const char* left, const char* right) {
        return content("left-column-height") == left && content("right-column-height") == right;
    };

    context->Update();
    const float initialLeft = liquidHeight("left-communicating-column-liquid");
    const float initialRight = liquidHeight("right-communicating-column-liquid");
    const double initialEnergy = number("column-gravitational-energy");
    const bool starting = heights("15.00 mm", "5.00 mm") && balanced() &&
        initialLeft > 100.0f && initialRight > 30.0f && initialLeft > 2.0f * initialRight &&
        content("column-elapsed-seconds") == "0.0 ms" && number("column-volume-flow") == 0.0 &&
        number("column-hydrostatic-head") > 185.0 && number("column-hydrostatic-head") < 190.0;
    const bool first = click("advance-columns-eighth-period") && heights("13.54 mm", "6.46 mm") && balanced() &&
        number("column-volume-flow") > 3.5 && number("column-volume-flow") < 3.7 &&
        liquidHeight("left-communicating-column-liquid") < initialLeft &&
        liquidHeight("right-communicating-column-liquid") > initialRight;
    const bool levelInMotion = click("advance-columns-eighth-period") && heights("10.00 mm", "10.00 mm") && balanced() &&
        number("column-hydrostatic-head") == 0.0 && number("column-volume-flow") > 5.0 &&
        std::abs(liquidHeight("left-communicating-column-liquid") - liquidHeight("right-communicating-column-liquid")) < 0.1f &&
        std::abs(number("column-kinetic-energy") + number("column-gravitational-energy") - initialEnergy) < 0.002;
    const bool reversed = click("advance-columns-quarter-period") && heights("5.00 mm", "15.00 mm") && balanced() &&
        number("column-volume-flow") == 0.0 && number("column-hydrostatic-head") < -185.0 &&
        click("advance-columns-eighth-period") && number("column-volume-flow") < -3.5 && balanced();
    const bool resting = click("start-equal-columns") && heights("10.00 mm", "10.00 mm") &&
        click("advance-columns-quarter-period") && heights("10.00 mm", "10.00 mm") &&
        number("column-volume-flow") == 0.0 && number("column-kinetic-energy") == 0.0 && balanced();
    const bool reset = click("reset-connected-columns") && heights("10.00 mm", "10.00 mm") &&
        content("column-elapsed-seconds") == "0.0 ms" && click("start-unequal-columns") &&
        heights("15.00 mm", "5.00 mm") && content("column-elapsed-seconds") == "0.0 ms" && balanced();
    std::printf("[connected-columns] Initial %s, transfer %s, level in motion %s, reversal %s, rest %s, reset %s.\n",
        starting ? "PASS" : "FAIL", first ? "PASS" : "FAIL", levelInMotion ? "PASS" : "FAIL",
        reversed ? "PASS" : "FAIL", resting ? "PASS" : "FAIL", reset ? "PASS" : "FAIL");
    return starting && first && levelInMotion && reversed && resting && reset;
}

} // namespace derivean::application::test
