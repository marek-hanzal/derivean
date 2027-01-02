#pragma once

#include "device/schema/DisplayOutputMode.hpp"
#include "device/schema/FramePacingPolicy.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <string>
#include <string_view>

namespace derivean::application::ui {

inline void markPauseMenuChipChosen(Rml::ElementDocument& document, std::string_view elementIdentifier, bool chosen) {
    if (auto* buttonElement = document.GetElementById(std::string{elementIdentifier}); buttonElement != nullptr) {
        buttonElement->SetClass("chosen", chosen);
    }
}

inline void syncPauseMenuFramePacingButtons(Rml::ElementDocument& document,
                                            render::device::FramePacingPolicy activePolicy,
                                            render::device::QuietLaptopModeSetting activeQuietSetting,
                                            render::device::HighDynamicRangePreference activeHdrPreference =
                                                render::device::HighDynamicRangePreference::Automatic,
                                            bool activeAudioEnabled = true) {
    using render::device::FramePacingPolicy;
    using render::device::HighDynamicRangePreference;
    using render::device::QuietLaptopModeSetting;

    markPauseMenuChipChosen(document, "framePacingPolicy_adaptive",
                            activePolicy == FramePacingPolicy::AdaptiveDisplayRefresh);
    markPauseMenuChipChosen(document, "framePacingPolicy_cap60", activePolicy == FramePacingPolicy::LowLatencyCap60);
    markPauseMenuChipChosen(document, "framePacingPolicy_cap120", activePolicy == FramePacingPolicy::LowLatencyCap120);
    markPauseMenuChipChosen(document, "framePacingPolicy_quietLaptop", activePolicy == FramePacingPolicy::QuietLaptop);

    markPauseMenuChipChosen(document, "quietLaptopMode_auto", activeQuietSetting == QuietLaptopModeSetting::Automatic);
    markPauseMenuChipChosen(document, "quietLaptopMode_on", activeQuietSetting == QuietLaptopModeSetting::Enabled);
    markPauseMenuChipChosen(document, "quietLaptopMode_off", activeQuietSetting == QuietLaptopModeSetting::Disabled);

    markPauseMenuChipChosen(document, "hdrDisplayOutput_auto",
                            activeHdrPreference == HighDynamicRangePreference::Automatic);
    markPauseMenuChipChosen(document, "hdrDisplayOutput_off",
                            activeHdrPreference == HighDynamicRangePreference::ForceSdr);

    markPauseMenuChipChosen(document, "audioEnabled_on", activeAudioEnabled);
    markPauseMenuChipChosen(document, "audioEnabled_off", !activeAudioEnabled);
}

} // namespace derivean::application::ui
