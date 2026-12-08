#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace derivean::application::test {

bool verifyGranularSlopeInspector(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1280, 720, 1.0f, "ui/granular-slope.rml")) {
        std::fprintf(stderr, "[granular-slope] Could not load the inspector document.\n");
        return false;
    }
    if (!inspector.initializeGranularSlopePreview()) {
        std::fprintf(stderr, "[granular-slope] Could not initialize the fixture controls.\n");
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (document == nullptr) {
        std::fprintf(stderr, "[granular-slope] Inspector document is missing.\n");
        return false;
    }
    auto* diagram = document->GetElementById("granular-slope-drawing");
    auto* leftFill = document->GetElementById("granular-slope-left-fill");
    auto* rightFill = document->GetElementById("granular-slope-right-fill");
    if (diagram == nullptr || leftFill == nullptr || rightFill == nullptr) {
        std::fprintf(stderr, "[granular-slope] The diagram or a cell is missing.\n");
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
        return content("granular-slope-total-mass") == "1.000 kg" &&
            std::abs(number("granular-slope-mass-drift")) < 1e-14 &&
            std::abs(number("granular-slope-energy-drift")) < 1e-14;
    };
    const auto heights = [&](const char* left, const char* right) {
        return content("granular-slope-left-height") == left && content("granular-slope-right-height") == right;
    };

    context->Update();
    const auto drawingSize = diagram->GetBox().GetSize(Rml::BoxArea::Content);
    const auto fillHeight = [](Rml::Element& fill) { return fill.GetBox().GetSize(Rml::BoxArea::Content).y; };
    const float mildLeft = fillHeight(*leftFill);
    const float mildRight = fillHeight(*rightFill);
    const bool starting = content("granular-slope-phase") == "Ready" && content("granular-slope-start-angle") == "37.9°" &&
        content("granular-slope-stop-angle") == "33.7°" && content("granular-slope-angle") == "21.27°" &&
        heights("79.69 mm", "52.83 mm") && balanced() &&
        drawingSize.x > 240.0f && std::abs(drawingSize.x - drawingSize.y) < 0.1f &&
        mildLeft > mildRight && mildLeft < drawingSize.y;
    const bool mild = click("relax-granular-slope") && content("granular-slope-phase") == "Stable" &&
        heights("79.69 mm", "52.83 mm") && number("granular-slope-transferred-mass") == 0.0 &&
        number("granular-slope-dissipated-energy") == 0.0 && balanced() &&
        fillHeight(*leftFill) == mildLeft && fillHeight(*rightFill) == mildRight;
    const bool steep = click("select-steep-granular-slope") && content("granular-slope-angle") == "49.42°" &&
        heights("106.54 mm", "25.97 mm") && balanced();
    const float steepLeft = fillHeight(*leftFill);
    const float steepRight = fillHeight(*rightFill);
    const bool settled = click("relax-granular-slope") && content("granular-slope-phase") == "Settled" &&
        content("granular-slope-angle") == "33.70°" && heights("89.27 mm", "43.25 mm") &&
        content("granular-slope-transferred-mass") == "130.4 g" && content("granular-slope-dissipated-energy") == "80.928 mJ" &&
        balanced() && fillHeight(*leftFill) < steepLeft && fillHeight(*rightFill) > steepRight;
    const bool repeated = click("relax-granular-slope") && heights("89.27 mm", "43.25 mm") &&
        content("granular-slope-transferred-mass") == "130.4 g" && content("granular-slope-dissipated-energy") == "80.928 mJ" && balanced();
    const bool reset = click("reset-granular-slope") && content("granular-slope-phase") == "Ready" &&
        heights("106.54 mm", "25.97 mm") && number("granular-slope-transferred-mass") == 0.0 &&
        click("select-mild-granular-slope") && heights("79.69 mm", "52.83 mm") && balanced();
    std::printf("[granular-slope] Initial %s, mild slope %s, steep preset %s, settled profile %s, repeat %s, reset %s.\n",
        starting ? "PASS" : "FAIL", mild ? "PASS" : "FAIL", steep ? "PASS" : "FAIL", settled ? "PASS" : "FAIL",
        repeated ? "PASS" : "FAIL", reset ? "PASS" : "FAIL");
    return starting && mild && steep && settled && repeated && reset;
}

} // namespace derivean::application::test
