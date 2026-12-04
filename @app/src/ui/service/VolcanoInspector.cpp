#include "ui/service/GameUi.hpp"

#include "calendar/type/Clock.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "planet/fn/WorldSnapshot.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::app {
namespace {

bool lavaFeeding(const derivean::seismology::GeoEvent& event, double now) {
    const auto stages = derivean::volcanism::volcanicFlowStages(event);
    return now >= stages.lavaStartSeconds && now < stages.lavaStartSeconds + stages.lavaDurationSeconds;
}

} // namespace

void GameUi::bindVolcanoInspector() {
    bindClick("btn-globe-volcanoes", [this] {
        if (callbacks_.onToggleGlobeVolcanoes) callbacks_.onToggleGlobeVolcanoes();
    });
    bindClick("btn-volcano-prev", [this] { selectVolcano(-1); });
    bindClick("btn-volcano-next", [this] { selectVolcano(1); });
    bindClick("btn-volcano-locate", [this] { selectVolcano(0); });
    bindClick("btn-volcano-visit", [this] {
        if (selectedVent_ && callbacks_.onTeleportGlobeTarget) callbacks_.onTeleportGlobeTarget(*selectedVent_);
    });
    bindClick("btn-volcano-jump", [this] {
        if (selectedEruptionStart_ && callbacks_.onJumpToEruption) callbacks_.onJumpToEruption(*selectedEruptionStart_);
    });
}

void GameUi::selectVolcano(int step) {
    if (volcanoes_.empty()) return;
    const auto selected = std::ranges::find_if(volcanoes_, [this](const auto& entry) {
        return entry.event.cell == selectedVentCell_;
    });
    const int count = int(volcanoes_.size());
    const int index = selected == volcanoes_.end() ? 0 : (int(selected - volcanoes_.begin()) + step + count) % count;
    const auto& target = volcanoes_[index].event;
    selectedVentCell_ = target.cell;
    selectedVent_ = target.unitDir;
    // Refresh the destination from the same entry before accepting another click.
    selectedEruptionStart_ = volcanoes_[index].ongoing ? std::nullopt : std::optional{target.startSeconds};
    if (callbacks_.onFocusGlobeTarget) callbacks_.onFocusGlobeTarget(target.unitDir);
}

void GameUi::updateVolcanoInspector(const derivean::Frame& frame, const derivean::planet::Planet* planet,
                                    const InputState& input, float aspect, double widthDp, double heightDp) {
    const bool inspectorMode = (input.globeMode == GlobeMode::Inspector);
    const bool open = inspectorMode && input.globeVolcanoes;
    setActiveClass("btn-globe-volcanoes", open);
    setVisible("globe-volcano-card", open);
    setVisible("globe-weather-card", inspectorMode && !open);
    if (!open) {
        wasVolcanoInspectorOpen_ = false;
        setVisible("globe-volcano-pin", false);
        return;
    }

    const std::optional<planet::PlanetSummary> pSum = planet ? std::optional{planet::planetMeta(*planet)} : std::nullopt;
    if (pSum && (volcanoSeed_ != pSum->seed || volcanoEpoch_ != pSum->ageYears)) {
        volcanoSeed_ = pSum->seed;
        volcanoEpoch_ = pSum->ageYears;
        selectedVentCell_ = -1;
        wasVolcanoInspectorOpen_ = false;
    }
    const double now = frame.calendar.seconds;
    volcanoes_.clear();
    if (planet) {
        for (const auto& vent : planet::planetVolcanicVents(*planet)) {
            if (auto forecast = derivean::volcanism::volcanicForecast(vent.site, now)) volcanoes_.push_back(*forecast);
        }
    }
    std::ranges::sort(volcanoes_, [](const auto& left, const auto& right) {
        if (left.ongoing != right.ongoing) return left.ongoing;
        if (left.event.submarine != right.event.submarine) return !left.event.submarine;
        if (left.event.startSeconds != right.event.startSeconds) return left.event.startSeconds < right.event.startSeconds;
        return left.event.cell < right.event.cell;
    });

    setVisible("volcano-controls", !volcanoes_.empty());
    if (volcanoes_.empty()) {
        setText("globe-volcano-position", "");
        char empty[170]{};
        if (pSum) std::snprintf(empty, sizeof(empty), "No eruptible magma chambers in this epoch<br/>Primitive mantle %.1f wt%% SiO₂",
                                pSum->primitiveSilicaMassFraction * 100.0);
        setText("globe-volcano-summary", pSum ? empty : "Loading volcanic centres…");
        selectedVent_.reset();
        selectedEruptionStart_.reset();
        setVisible("globe-volcano-pin", false);
        return;
    }

    auto selected = std::ranges::find_if(volcanoes_, [this](const auto& entry) {
        return entry.event.cell == selectedVentCell_;
    });
    if (selected == volcanoes_.end()) selected = volcanoes_.begin();
    const auto& forecast = *selected;
    const auto& event = forecast.event;
    selectedVentCell_ = event.cell;
    selectedVent_ = event.unitDir;
    selectedEruptionStart_ = forecast.ongoing ? std::nullopt : std::optional{event.startSeconds};
    if (!wasVolcanoInspectorOpen_ && callbacks_.onFocusGlobeTarget) callbacks_.onFocusGlobeTarget(event.unitDir);
    wasVolcanoInspectorOpen_ = true;

    const double lat = std::asin(std::clamp(event.unitDir.z, -1.0, 1.0));
    const double lon = std::atan2(event.unitDir.y, event.unitDir.x);
    constexpr double deg = 180.0 / std::numbers::pi;
    const bool feeding = forecast.previous && lavaFeeding(*forecast.previous, now);
    const char* status = forecast.ongoing ? "Erupting" : feeding ? "Lava effusing" : "Recharging";
    const auto clock = formatWorldClock(event.startSeconds, frame.calendarEpoch, frame.solarDay, lon);
    const auto rock = derivean::material::definitionOf(derivean::petrology::volcanicRock(event.silicaMassFraction)).name;
    char index[32], summary[360];
    std::snprintf(index, sizeof(index), "%zu / %zu", size_t(selected - volcanoes_.begin()) + 1, volcanoes_.size());
    std::snprintf(summary, sizeof(summary),
                  "%s%s<br/>%.3f°%c %.3f°%c<br/>Melt %.*s · %.1f wt%% SiO₂<br/>Chamber %.2f / %.2f MPa<br/>Magma supply %.2f m³/s<br/>%s %s",
                  status, event.submarine ? " · Submarine" : "",
                  std::abs(lat) * deg, lat >= 0.0 ? 'N' : 'S', std::abs(lon) * deg, lon >= 0.0 ? 'E' : 'W',
                  int(rock.size()), rock.data(), event.silicaMassFraction * 100.0,
                  forecast.pressurePa * 1e-6, forecast.thresholdPa * 1e-6, forecast.magmaSupplyM3S,
                  forecast.ongoing ? "Onset" : "Next onset", clock.display.c_str());
    setText("globe-volcano-position", index);
    setText("globe-volcano-summary", summary);
    setVisible("btn-volcano-jump", selectedEruptionStart_.has_value());
    setVisible("btn-volcano-prev", volcanoes_.size() > 1);
    setVisible("btn-volcano-next", volcanoes_.size() > 1);
    setVisible("volcano-clock-hint", input.timeRate <= 0.001);

    const auto pin = derivean::render::GlobeRenderer::project(event.unitDir, aspect, input.globeView);
    const double x = pin.normX * widthDp;
    const double y = pin.normY * heightDp;
    const bool showPin = pin.visible && x >= 0.0 && x <= widthDp && y >= 0.0 && y <= heightDp;
    setVisible("globe-volcano-pin", showPin);
    if (showPin) {
        if (auto* element = doc_->GetElementById("globe-volcano-pin")) {
            char left[32], top[32];
            std::snprintf(left, sizeof(left), "%.1fdp", x);
            std::snprintf(top, sizeof(top), "%.1fdp", y);
            element->SetProperty("left", left);
            element->SetProperty("top", top);
        }
        setActiveClass("globe-volcano-pin", forecast.ongoing || feeding);
    }
}

} // namespace derivean::app
