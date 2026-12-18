// Cohesive DiagnosticHud UI action & RmlUi click/change command router (~255 lines).
#include "matter/fn/MaterialFields.hpp"
#include "mcp/constant/PlanetLayers.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>
#include <string_view>

namespace derivean::application::ui {
namespace {

using engine::planetRun::Phase;

} // namespace

void DiagnosticHud::activate(const std::string& action) {
    if (action == "dismissStorageNotice") {
        dismissBanner("storageNotice");
        return;
    }
    if (action == "dismissFeedback") {
        dismissBanner("feedback");
        return;
    }
    if (action == "quit" || action == "menuQuit") {
        requestQuit();
        return;
    }
    if (action == "menuResume") {
        showHomeMenu(false);
        return;
    }
    if (action == "openMenu") {
        showHomeMenu(!homeMenuVisible_);
        return;
    }
    if (action == "help") {
        showHelp(!helpVisible_);
        return;
    }
    if (action == "menuHelp") {
        showHelp(true);
        return;
    }
    if (action == "closeHelp") {
        showHelp(false);
        return;
    }
    if (action == "inspect") {
        showInspector(!inspectorVisible());
        return;
    }
    if (action == "newPlanet" || action == "menuNewPlanet") {
        showSetup(true);
        return;
    }
    if (action == "customPlanet") {
        customSetup_ = true;
        if (planet_) {
            openForm(*document_, planet_->read().configuration, displayedRun_ != 0U);
        }
        cancelPointerInteractions(true);
        updateLayout();
        return;
    }
    if (action == "cancel") {
        if (displayedRun_ != 0U) {
            showSetup(false);
        } else {
            customSetup_ = false;
            cancelPointerInteractions(true);
            updateLayout();
        }
        return;
    }
    if (action.starts_with("physicsStage_")) {
        if (const auto parsedStage = readWholeNumber(std::string_view{action}.substr(13U), "Physics stage");
            parsedStage && simulation::planetInitialization::isValidPhysicsStageValue(*parsedStage)) {
            setFormPhysicsStage(*document_, static_cast<simulation::planetInitialization::PhysicsStage>(*parsedStage));
            refreshForm(*document_, displayedRun_ != 0U);
        }
        return;
    }
    if (!planet_) {
        return;
    }
    if (handleMapOverlayAction(action)) {
        return;
    }
    if (action == "savePlanet" || action == "menuSavePlanet" || action == "loadPlanet" || action == "menuLoadPlanet") {
        // Save/Load controls are permanently disabled during first-class history migration.
        return;
    }
    if (action == "play") {
        if (auto started = planet_->play(); !started) {
            label(*document_, "playError", started.error());
        } else {
            clearTransientNotices();
            showSetup(false);
        }
        return;
    }
    if (action == "start") {
        auto config = readForm(*document_);
        if (!config) {
            setFeedback(config.error());
            return;
        }
        if (auto started = planet_->start(*config); !started) {
            setFeedback(started.error());
        } else {
            clearTransientNotices();
            showSetup(false);
        }
        return;
    }

    const auto currentStatus = planet_->read();
    const bool dayTime =
        currentStatus.snapshot && currentStatus.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime;
    PlanetControl::Result outcome{};
    if (action == "one") {
        outcome = dayTime ? planet_->advanceDayTime(simulation::time::ExactSeconds{60}) : planet_->advance(1U);
    } else if (action == "two") {
        outcome = dayTime ? planet_->advanceDayTime(simulation::time::ExactSeconds{3600}) : planet_->advance(2U);
    } else if (action == "five") {
        outcome = dayTime ? planet_->advanceDayTime(simulation::time::ExactSeconds{86400}) : planet_->advance(5U);
    } else if (action == "playback") {
        const auto phase = currentStatus.phase;
        outcome = (phase == Phase::running || phase == Phase::initializing) ? planet_->pause() : planet_->resume();
    } else if (action == "timeMode") {
        outcome = dayTime ? planet_->returnToDeepTime() : planet_->enterDayTime();
    } else if (action == "runTo") {
        auto target = readWholeNumber(field(*document_, "destination").GetValue(), "Target step");
        outcome = target ? planet_->runTo(*target) : std::unexpected(target.error());
    } else if (action == "zoomIn") {
        outcome = planet_->zoom(1.3);
    } else if (action == "zoomOut") {
        outcome = planet_->zoom(1.0 / 1.3);
    } else if (action == "resetView") {
        outcome = planet_->resetCamera();
    } else if (action == "daylight") {
        outcome = planet_->setDaylight(!planet_->view().daylight);
    } else if (action == "flatMap" || action == "globeMode" || action == "mapMode") {
        if (action == "flatMap") {
            outcome = planet_->surfaceActive() ? planet_->toggleSurfaceMapOverlay() : planet_->toggleFlatMap();
        } else {
            const bool enableMap = action == "mapMode";
            outcome =
                planet_->surfaceActive() ? planet_->setSurfaceMapOverlay(enableMap) : planet_->setFlatMap(enableMap);
        }
        if (outcome && planet_->surfaceActive()) {
            surfaceModeActive_ = planet_->surfaceActive();
            surfaceMapOverlayOpen_ = planet_->surfaceMapOverlayOpen();
            if (!surfaceMapOverlayOpen_) {
                closeAllMapOverlays();
            }
            updateLayout();
        }
    } else if (action == "grid") {
        outcome = (planet_->surfaceActive() && !planet_->surfaceMapOverlayOpen()) ? planet_->toggleSurfaceVoxelGrid()
                                                                                  : planet_->toggleShowGrid();
    } else if (action == "nextLayer") {
        outcome = planet_->cycleLayer();
        refreshMapOverlays();
    } else if (action == "nextVectorOverlay") {
        outcome = planet_->cycleVectorOverlay();
        refreshMapOverlays();
    } else if (action == "top") {
        outcome = planet_->setDepth(0.0);
        if (outcome) {
            field(*document_, "depth").SetValue("0");
            updateDepthButtonState(*document_);
        }
    } else if (action == "center") {
        const auto status = planet_->read();
        const auto selection = planet_->view().selection;
        if (status.snapshot && selection) {
            const auto surface =
                world::querySurfaceAtDirection(*status.snapshot->sample->matter, selection->surfaceDirectionUnit);
            outcome = planet_->setDepth(surface.surfaceRadiusMeters);
        } else {
            outcome = std::unexpected("Select a site on the planet first.");
        }
        if (outcome && planet_->view().selection) {
            field(*document_, "depth")
                .SetValue(std::to_string(static_cast<std::uint64_t>(planet_->view().selection->depthMeters)));
            updateDepthButtonState(*document_);
        }
    } else if (action == "applyDepth") {
        auto depth = readDepth(field(*document_, "depth").GetValue());
        outcome = depth ? planet_->setDepth(*depth) : std::unexpected(depth.error());
    } else if (action.starts_with("inspectorVector_")) {
        if (const auto vectorOverlay = findPlanetVectorOverlayByKey(std::string_view{action}.substr(16U));
            vectorOverlay) {
            outcome = planet_->setVectorOverlay(*vectorOverlay);
            refreshMapOverlays();
        }
    } else if (const auto layer = findPlanetLayerByKey(action); layer) {
        outcome = planet_->setLayer(*layer);
        refreshMapOverlays();
    }

    setFeedback(outcome ? std::string{} : outcome.error());
}

void DiagnosticHud::ProcessEvent(Rml::Event& event) {
    auto* target = event.GetTargetElement();
    if (!target) {
        return;
    }
    if (event.GetId() == Rml::EventId::Change) {
        if (setupVisible_ && customSetup_) {
            refreshForm(*document_, displayedRun_ != 0U);
        } else if (target->GetId() == "destination" && planet_ != nullptr) {
            updateRunToButtonState(*document_, planet_->read());
        } else if (target->GetId() == "depth") {
            updateDepthButtonState(*document_);
        }
        return;
    }
    if (event.GetId() == Rml::EventId::Click) {
        for (auto* current = target; current != nullptr; current = current->GetParentNode()) {
            const auto& identifier = current->GetId();
            if (!identifier.empty() && current->GetTagName() == "button") {
                buttonCommandHandled_ = true;
                if (!current->IsClassSet("inactive") && !current->IsPseudoClassSet("disabled") &&
                    current->IsVisible(true)) {
                    activate(identifier);
                }
                return;
            }
            if (identifier == "storageNotice" || identifier == "feedback") {
                buttonCommandHandled_ = true;
                if (current->IsVisible(true)) {
                    dismissBanner(identifier);
                }
                return;
            }
        }
    }
}

} // namespace derivean::application::ui
