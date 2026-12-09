#include "GpuContractTests.hpp"

#include "mixture-inspector/fn/PublishMixtureCooling.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

bool verifyMixtureInspector(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 1280U, 720U, 1.0f, "ui/mixture-cooling.rml")) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context != nullptr && context->GetNumDocuments() > 0 ? context->GetDocument(0) : nullptr;
    if (document == nullptr || !ui::publishMixtureCooling(inspector, 0.0)) {
        return false;
    }

    double removedHeat = 0.0;
    const auto click = [&](const char* identifier) {
        context->Update();
        auto* button = document->GetElementById(identifier);
        if (button == nullptr) {
            return false;
        }
        const auto center = button->GetAbsoluteOffset(Rml::BoxArea::Border) +
            0.5f * button->GetBox().GetSize(Rml::BoxArea::Border);
        inspector.processMouseButtonDown(center.x, center.y, 0);
        inspector.processMouseButtonUp(center.x, center.y, 0);
        const auto request = inspector.consumePendingMixtureHeatControl();
        if (!request) {
            return false;
        }
        const double requestedHeat = request->action == ui::MixtureHeatControl::Action::Reset ? 0.0 :
            removedHeat + request->removalJoules;
        const auto accepted = ui::publishMixtureCooling(inspector, requestedHeat);
        if (!accepted) {
            return false;
        }
        removedHeat = *accepted;
        return true;
    };
    auto* temperature = document->GetElementById("mixture-temperature");
    auto* removed = document->GetElementById("mixture-heat-removed");
    auto* ironMelt = document->GetElementById("mixture-iron-melt");
    auto* ironLatent = document->GetElementById("mixture-iron-latent");
    auto* peridotiteMelt = document->GetElementById("mixture-peridotite-melt");
    if (!temperature || !removed || !ironMelt || !ironLatent || !peridotiteMelt) {
        return false;
    }
    const bool startsMolten = temperature->GetInnerRML() == "2053.15 K" && removed->GetInnerRML() == "0.00 kJ" &&
        ironMelt->GetInnerRML() == "100.0%" && peridotiteMelt->GetInnerRML() == "100.0%";
    const bool firstCrystals = click("withdraw-heat-100-kilojoules") && temperature->GetInnerRML() == "1980.92 K" &&
        ironMelt->GetInnerRML() == "100.0%" && peridotiteMelt->GetInnerRML() == "89.6%";
    const bool ironPlateau = click("withdraw-heat-100-kilojoules") && click("withdraw-heat-100-kilojoules") &&
        click("withdraw-heat-25-kilojoules") && click("withdraw-heat-25-kilojoules") &&
        removed->GetInnerRML() == "350.00 kJ" && temperature->GetInnerRML() == "1811.00 K" &&
        ironMelt->GetInnerRML() == "76.9%" && ironLatent->GetInnerRML() == "14.74 kJ" && peridotiteMelt->GetInnerRML() == "65.1%" &&
        click("withdraw-heat-25-kilojoules") && removed->GetInnerRML() == "375.00 kJ" &&
        temperature->GetInnerRML() == "1811.00 K" && ironMelt->GetInnerRML() == "37.8%" &&
        ironLatent->GetInnerRML() == "39.74 kJ" && peridotiteMelt->GetInnerRML() == "65.1%";
    const bool reset = click("reset-mixture") && temperature->GetInnerRML() == "2053.15 K" && removed->GetInnerRML() == "0.00 kJ";
    const bool passed = startsMolten && firstCrystals && ironPlateau && reset;
    std::printf("[test] Mixture inspector initial, first crystals, iron plateau and reset: %s %s %s %s\n",
        startsMolten ? "PASS" : "FAIL", firstCrystals ? "PASS" : "FAIL", ironPlateau ? "PASS" : "FAIL", reset ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
