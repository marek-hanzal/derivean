// Cohesive desktop keyboard input router (268 lines): handles global overlays (Esc, Tab, F1, F3, F4, F5/F9, F6, I),
// form field entry, 3D surface delegation, and orbital/flat-map navigation shortcuts.
#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Element.h>
#include <numbers>

namespace derivean::application::ui {

void DiagnosticHud::handleKeyboard(const SDL_KeyboardEvent& event) {
    if (!panelVisibility_.interactive || !context_ || !document_) {
        return;
    }
    const SDL_Keycode key = event.key;
    const bool inField = input::editing(*context_);
    const bool enter = key == SDLK_RETURN || key == SDLK_KP_ENTER;

    if (key == SDLK_ESCAPE) {
        if (event.repeat) {
            return;
        }
        if (panelVisibility_.helpVisible) {
            showHelp(false);
        } else if (archiveBrowser_.visible) {
            closeArchiveBrowser();
        } else if (panelVisibility_.setupVisible) {
            if (panelVisibility_.displayedRun != 0U) {
                showSetup(false);
            } else if (panelVisibility_.customSetup) {
                panelVisibility_.customSetup = false;
                updateLayout();
            }
        } else if (panelVisibility_.homeMenuVisible) {
            showHomeMenu(false);
        } else if (inField) {
            document_->Focus();
        } else if (mapOverlay_.bolidePopoverOpen) {
            closeBolidePopover();
        } else if (mapOverlay_.openPopoverPointIdentifier.isValid()) {
            closePointOfInterestPopover();
        } else if (mapOverlay_.openArchetypePopoverPinIdentifier.isValid()) {
            closeArchetypePopover();
        } else if (panelVisibility_.legendPanelVisible || panelVisibility_.mapLayersPanelVisible ||
                   panelVisibility_.archetypesPanelVisible) {
            panelVisibility_.legendPanelVisible = false;
            panelVisibility_.mapLayersPanelVisible = false;
            panelVisibility_.archetypesPanelVisible = false;
            refreshMapOverlays();
        } else if (panelVisibility_.surfaceInspectorVisible && panelVisibility_.surfaceModeActive &&
                   !panelVisibility_.surfaceMapOverlayOpen) {
            closeSurfaceInspector();
        } else if (inspectorVisible() && !panelVisibility_.surfaceModeActive) {
            showInspector(false);
        } else if (panelVisibility_.displayedRun != 0U) {
            releaseSurfacePointerLock();
            showHomeMenu(true);
        }
        return;
    }
    if (key == SDLK_TAB) {
        if (event.repeat) {
            return;
        }
        if (!inField && !hasBlockingModalOpen() && panelVisibility_.globeAvailable) {
            releaseSurfacePointerLock();
            activate("flatMap");
        } else {
            context_->ProcessKeyDown(Rml::Input::KI_TAB, input::modifiers(event.mod));
        }
        return;
    }
    if (key == SDLK_F1) {
        if (!event.repeat) {
            showHelp(!panelVisibility_.helpVisible);
        }
        return;
    }
    if (key == SDLK_F3) {
        if (!event.repeat && !(event.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT | SDL_KMOD_CTRL))) {
            togglePerformanceOverlay();
        }
        return;
    }
    if (key == SDLK_F4) {
        if (!event.repeat && !(event.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT | SDL_KMOD_CTRL))) {
            toggleClayGeometryMode();
        }
        return;
    }
    if (key == SDLK_F6) {
        if (!event.repeat && !(event.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT | SDL_KMOD_CTRL)) && planet_ != nullptr) {
            planet_->cycleTemporalResolutionMode();
            refreshResolutionModeControls();
        }
        return;
    }
    if (key == SDLK_PAGEUP || key == SDLK_PAGEDOWN) {
        auto& panel = element(*document_, panelVisibility_.helpVisible    ? "guide"
                                          : panelVisibility_.setupVisible ? "setup"
                                                                          : "details");
        const float amount = (key == SDLK_PAGEUP ? -0.8f : 0.8f) * panel.GetClientHeight();
        panel.SetScrollTop(panel.GetScrollTop() + amount);
        return;
    }
    if (inField) {
        if (enter) {
            if (!event.repeat) {
                activate(panelVisibility_.setupVisible ? "start" : "runTo");
            }
        } else if (const auto identifier = input::editingKey(key); identifier != Rml::Input::KI_UNKNOWN) {
            context_->ProcessKeyDown(identifier, input::modifiers(event.mod));
        }
        return;
    }
    if (event.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT)) {
        return;
    }
    if (key == SDLK_F5 || key == SDLK_F9) {
        if (!event.repeat && !(event.mod & SDL_KMOD_CTRL)) {
            activate(key == SDLK_F5 ? "savePlanet" : "quickLoadPlanet");
        }
        return;
    }
    if (enter) {
        if (event.repeat) {
            return;
        }
        auto* focus = context_->GetFocusElement();
        if (focus && focus->GetTagName() == "button" && focus->IsVisible(true)) {
            context_->ProcessKeyDown(Rml::Input::KI_RETURN, 0);
        } else if (panelVisibility_.setupVisible && !panelVisibility_.helpVisible) {
            activate(panelVisibility_.customSetup ? "start" : "play");
        }
        return;
    }
    if (key == SDLK_I && !hasBlockingModalOpen() && panelVisibility_.globeAvailable) {
        if (!event.repeat) {
            if (panelVisibility_.surfaceModeActive && !panelVisibility_.surfaceMapOverlayOpen) {
                toggleSurfaceInspector();
            } else {
                showInspector(!inspectorVisible());
            }
        }
        return;
    }
    if (hasBlockingModalOpen() || !planet_) {
        return;
    }
    if (panelVisibility_.surfaceModeActive && !panelVisibility_.surfaceMapOverlayOpen) {
        handleSurfaceKeyboard(event);
        return;
    }
    if (event.mod & SDL_KMOD_CTRL) {
        return;
    }

    const SDL_Keycode shortcut = event.scancode == SDL_SCANCODE_1   ? SDLK_1
                                 : event.scancode == SDL_SCANCODE_2 ? SDLK_2
                                 : event.scancode == SDL_SCANCODE_5 ? SDLK_5
                                                                    : key;
    constexpr double turnRadians = std::numbers::pi / 12.0;
    switch (shortcut) {
    case SDLK_N:
        if (!event.repeat) {
            activate("toggleAtlasLabels");
        }
        break;
    case SDLK_1:
    case SDLK_KP_1:
        activate("one");
        break;
    case SDLK_2:
    case SDLK_KP_2:
        activate("two");
        break;
    case SDLK_5:
    case SDLK_KP_5:
        activate("five");
        break;
    case SDLK_SPACE:
        if (!event.repeat) {
            activate("playback");
        }
        break;
    case SDLK_T:
        if (!event.repeat) {
            activate("timeMode");
        }
        break;
    case SDLK_F:
        if (!event.repeat) {
            activate("fastGeneration");
        }
        break;
    case SDLK_G:
        if (!event.repeat) {
            activate("grid");
        }
        break;
    case SDLK_C:
        if (!event.repeat) {
            activate("contours");
        }
        break;
    case SDLK_P:
        if (!event.repeat) {
            activate("toggleProjection");
        }
        break;
    case SDLK_L:
        if (!event.repeat) {
            activate("toggleLegendPanel");
        }
        break;
    case SDLK_M:
        if (!event.repeat) {
            activate("toggleMapLayersPanel");
        }
        break;
    case SDLK_V:
        if (!event.repeat) {
            activate("nextVectorOverlay");
        }
        break;
    case SDLK_A:
        if (!event.repeat) {
            activate("toggleArchetypesPanel");
        }
        break;
    case SDLK_R:
        activate("resetView");
        break;
    case SDLK_D:
        if (!event.repeat) {
            activate("daylight");
        }
        break;
    case SDLK_LEFT:
        rotate(-turnRadians, 0.0);
        break;
    case SDLK_RIGHT:
        rotate(turnRadians, 0.0);
        break;
    case SDLK_UP:
        rotate(0.0, turnRadians);
        break;
    case SDLK_DOWN:
        rotate(0.0, -turnRadians);
        break;
    case SDLK_PLUS:
    case SDLK_EQUALS:
    case SDLK_KP_PLUS:
        zoom(1.25);
        break;
    case SDLK_MINUS:
    case SDLK_KP_MINUS:
        zoom(0.8);
        break;
    default:
        break;
    }
}

} // namespace derivean::application::ui
