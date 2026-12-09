#pragma once

#include "floating-crack-transfer/schema/FloatingCrackTransferResult.hpp"

#include <optional>

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishFreeSurfaceCrackTransfer(Rml::ElementDocument& document,
    const std::optional<simulation::floatingCrackTransfer::FloatingCrackTransferResult>& transfer);

} // namespace derivean::application::ui
