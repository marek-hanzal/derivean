#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/Inspector.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <RmlUi/Core/Event.h>
#include <algorithm>
#include <numbers>

namespace derivean::application::ui {
namespace {
using engine::planetRun::Phase;
using engine::planetView::View;

PlanetControl::Result selectCenter(PlanetControl& planet, View view) {
    const auto* displayed = planet.presented();
    if (!displayed || !displayed->status.snapshot || !view.selection) {
        return std::unexpected("Select a position first.");
    }
    const auto center = displayed->status.snapshot->reference.centerOfMassMeters;
    auto& selection = *view.selection;
    if (selection.positionMeters != center) {
        selection.centerDirection = world::normalizeVector(world::subtractVectors(selection.positionMeters, center));
        selection.positionMeters = center;
    }
    return planet.setView(view);
}

PlanetControl::Result viewAction(PlanetControl& planet, Rml::ElementDocument& document, const std::string& action) {
    auto view = planet.view();
    if (action == "surface") {
        view.section.reset();
    } else if (action == "section") {
        return planet.setSection(view.section ? view.section->angleRadians : 0);
    } else if (action == "turnLeft" || action == "turnRight") {
        if (view.section) {
            const double turn = (action == "turnLeft" ? -1 : 1) * std::numbers::pi / 12;
            return planet.setSection(std::remainder(view.section->angleRadians + turn, 2 * std::numbers::pi));
        }
    } else if (action == "applyDepth") {
        const auto depth = readDepth(field(document, "depth").GetValue());
        return depth ? planet.setDepth(*depth) : std::unexpected(depth.error());
    } else if (action == "top") {
        return planet.setDepth(0);
    } else if (action == "center") {
        return selectCenter(planet, view);
    } else if (action == "resetView") {
        if (view.section) {
            view.section->zoom = 1;
        } else {
            view.longitudeRadians = View{}.longitudeRadians;
            view.latitudeRadians = View{}.latitudeRadians;
            view.zoom = 1;
        }
    } else if (action == "daylight") {
        view.daylight = !view.daylight;
    } else if (action == "nextLayer") {
        if (!view.section) {
            return std::unexpected("Open a section with S to view a physical layer.");
        }
        const auto current = std::ranges::find(layers, view.layer);
        view.layer = layers[(std::distance(layers.begin(), current) + 1) % layers.size()];
    } else {
        const auto control = std::ranges::find(layerControls, action);
        if (control == layerControls.end()) {
            return std::unexpected("Unknown planet control.");
        }
        view.layer = layers[std::distance(layerControls.begin(), control)];
    }
    return planet.setView(view);
}

PlanetControl::Result planetAction(PlanetControl& planet, Rml::ElementDocument& document, const std::string& action) {
    if (action == "one" || action == "two" || action == "five") {
        return planet.advance(action == "one" ? 1 : action == "two" ? 2 : 5);
    }
    if (action == "runTo") {
        const auto target = readWholeNumber(field(document, "destination").GetValue(), "Target step");
        return target ? planet.runTo(*target) : std::unexpected(target.error());
    }
    if (action == "playback") {
        const auto phase = planet.read().phase;
        if (phase == Phase::pauseRequested || phase == Phase::empty) {
            return std::unexpected("Wait for a complete state.");
        }
        return phase == Phase::paused || phase == Phase::failed ? planet.resume() : planet.pause();
    }
    if (action == "enterDayTime") {
        return planet.enterDayTime();
    }
    if (action == "oneSecond") {
        return planet.advanceDayTime(simulation::time::ExactSeconds{1});
    }
    return viewAction(planet, document, action);
}
} // namespace

void DiagnosticHud::ProcessEvent(Rml::Event& event) {
    auto* target = event.GetTargetElement();
    if (event.GetId() == Rml::EventId::Change) {
        if (setupVisible_) {
            refreshForm(*document_, displayedRun_ != 0);
        }
        return;
    }
    while (target && target->GetTagName() != "button") {
        target = target->GetParentNode();
    }
    if (target && !target->IsClassSet("inactive") && target->IsVisible(true)) {
        activate(target->GetId());
    }
}

void DiagnosticHud::activate(const std::string& action) {
    if (action == "quit") {
        running_ = false;
    } else if (action == "help" || action == "closeHelp") {
        showHelp(!helpVisible_);
    } else if (action == "inspect") {
        showInspector(!inspectorVisible());
    } else if (action == "newPlanet" || action == "cancel") {
        showSetup(action == "newPlanet");
    } else if (setupVisible_) {
        if (action == "coarse" || action == "standard" || action == "fine") {
            chooseResolution(*document_, action == "coarse" ? 0 : action == "standard" ? 1 : 2);
            refreshForm(*document_, displayedRun_ != 0);
        } else if (action == "start" && planet_) {
            const auto configuration = readForm(*document_);
            if (!configuration) {
                refreshForm(*document_, displayedRun_ != 0);
                return;
            }
            if (const auto started = planet_->start(*configuration)) {
                showSetup(false);
            } else {
                element(*document_, "validation").SetClass("error", true);
                label(*document_, "validation", started.error());
            }
        }
    } else if (planet_) {
        if (action == "zoomIn" || action == "zoomOut") {
            zoom(action == "zoomIn" ? 1.25 : 0.8);
            return;
        }
        const auto result = planetAction(*planet_, *document_, action);
        feedback_ = result ? "" : result.error();
        if (result && (action == "runTo" || action == "applyDepth")) {
            document_->Focus();
        }
        if (result && (action == "center" || action == "top")) {
            field(*document_, "depth").SetValue(action == "top" ? "0" : "");
        }
        updateFeedback();
    }
}

void DiagnosticHud::zoom(double factor) {
    if (!planet_ || !globeAvailable_) {
        return;
    }
    auto view = planet_->view();
    auto& magnification = view.section ? view.section->zoom : view.zoom;
    magnification =
        std::clamp(magnification * factor, engine::planetView::minimumZoom, engine::planetView::maximumZoom);
    const auto result = planet_->setView(view);
    feedback_ = result ? "" : result.error();
    updateFeedback();
}

void DiagnosticHud::rotate(double horizontalRadians, double verticalRadians) {
    if (!planet_ || !globeAvailable_) {
        return;
    }
    auto view = planet_->view();
    constexpr double halfTurn = std::numbers::pi;
    view.longitudeRadians = std::remainder(view.longitudeRadians + horizontalRadians, 2 * halfTurn);
    view.latitudeRadians = std::clamp(view.latitudeRadians + verticalRadians, -halfTurn / 2, halfTurn / 2);
    const auto result =
        view.section ? planet_->setSection(std::remainder(view.section->angleRadians + horizontalRadians, 2 * halfTurn))
                     : planet_->setView(view);
    feedback_ = result ? "" : result.error();
    updateFeedback();
}

void DiagnosticHud::selectPlace(float horizontal, float vertical) {
    if (!planet_ || !globeAvailable_) {
        return;
    }
    const auto* displayed = planet_->presented();
    if (!displayed) {
        return;
    }
    // A queued inspector toggle can change the next projection before this click reaches us.
    const auto viewport = ui::planetViewport(viewportWidthPixels_, viewportHeightPixels_, displayDensityScale_,
                                             displayed->inspectorVisible);
    const double density = displayDensityScale_;
    const auto result =
        planet_->pick((horizontal * density - viewport.x) / viewport.w, (vertical * density - viewport.y) / viewport.h);
    feedback_ = result ? "" : result.error();
    updateFeedback();
    if (result) {
        field(*document_, "depth").SetValue("");
        showInspector(true);
    }
}
} // namespace derivean::application::ui
