#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeRupture.hpp"

namespace Rml { class ElementDocument; }

namespace derivean::application::ui {

void publishFreeSurfaceCrackRupture(Rml::ElementDocument& document,
    const std::optional<simulation::crackBridgeRupture::CrackBridgeRupture>& reading, bool hasSolidBridge);

} // namespace derivean::application::ui
