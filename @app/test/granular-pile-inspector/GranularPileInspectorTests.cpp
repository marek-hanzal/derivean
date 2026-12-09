#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace derivean::application::test {

bool verifyGranularPileInspector(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1280, 720, 1.0f, "ui/granular-pile.rml") ||
        !inspector.initializeGranularPilePreview()) {
        std::fprintf(stderr, "[granular-pile] Could not initialize the inspector.\n");
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (document == nullptr) {
        std::fprintf(stderr, "[granular-pile] Inspector document is missing.\n");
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
        return consumedDown && consumedUp;
    };
    const auto number = [&](const char* identifier) {
        const auto value = content(identifier);
        char* end = nullptr;
        const double parsed = std::strtod(value.c_str(), &end);
        return end != value.c_str() ? parsed : std::numeric_limits<double>::quiet_NaN();
    };
    const auto fillHeight = [&](const char* identifier) {
        auto* fill = document->GetElementById(identifier);
        return fill ? fill->GetBox().GetSize(Rml::BoxArea::Content).y : -1.0f;
    };
    const auto faces = [&](const char* angle, const char* transfer) {
        return content("granular-pile-left-angle") == angle && content("granular-pile-right-angle") == angle &&
            content("granular-pile-left-transfer") == transfer && content("granular-pile-right-transfer") == transfer;
    };
    const auto balanced = [&] {
        return content("granular-pile-total-mass") == "1.500 kg" &&
            std::abs(number("granular-pile-energy-drift")) < 1e-14 && std::abs(number("granular-pile-mass-drift")) < 1e-14;
    };
    context->Update();
    const bool starting = content("granular-pile-phase") == "Ready" && content("granular-pile-center-height") == "84.16 mm" &&
        content("granular-pile-start-angle") == "37.9°" && content("granular-pile-stop-angle") == "33.7°" &&
        faces("21.27°", "0.0 g") && balanced();
    const bool mild = click("relax-granular-pile") && content("granular-pile-phase") == "Stable" &&
        faces("21.27°", "0.0 g") && number("granular-pile-dissipated-energy") == 0.0 && balanced();
    const bool steep = click("select-steep-granular-pile") && faces("49.42°", "0.0 g") && balanced();
    const float steepCenter = fillHeight("granular-pile-center-fill");
    const float steepLeft = fillHeight("granular-pile-left-fill");
    const float steepRight = fillHeight("granular-pile-right-fill");
    const bool settled = click("relax-granular-pile") && content("granular-pile-phase") == "Settled" &&
        faces("33.70°", "86.9 g") && content("granular-pile-center-height") == "96.94 mm" &&
        content("granular-pile-left-height") == "50.92 mm" && content("granular-pile-right-height") == "50.92 mm" &&
        content("granular-pile-gravity-work") == "107.905 mJ" && content("granular-pile-dissipated-energy") == "107.905 mJ" &&
        steepLeft > 0.0f && steepRight > 0.0f && steepCenter > steepLeft && steepCenter > steepRight &&
        fillHeight("granular-pile-center-fill") < steepCenter && fillHeight("granular-pile-left-fill") > steepLeft &&
        fillHeight("granular-pile-right-fill") > steepRight && balanced();
    const bool repeated = click("relax-granular-pile") && faces("33.70°", "86.9 g") &&
        content("granular-pile-dissipated-energy") == "107.905 mJ" && balanced();
    const bool reset = click("reset-granular-pile") && content("granular-pile-phase") == "Ready" &&
        faces("49.42°", "0.0 g") && balanced() &&
        click("select-mild-granular-pile") && faces("21.27°", "0.0 g") && balanced();

    std::printf("[granular-pile] Initial %s, mild pile %s, steep preset %s, two-face relaxation %s, repeat %s, reset %s.\n",
        starting ? "PASS" : "FAIL", mild ? "PASS" : "FAIL", steep ? "PASS" : "FAIL", settled ? "PASS" : "FAIL",
        repeated ? "PASS" : "FAIL", reset ? "PASS" : "FAIL");
    return starting && mild && steep && settled && repeated && reset;
}

} // namespace derivean::application::test
