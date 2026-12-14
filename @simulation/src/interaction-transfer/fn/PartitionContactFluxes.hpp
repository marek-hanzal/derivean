#pragma once
#include "interaction-transfer/schema/SelectedContactFlux.hpp"
#include "refinement-flux/schema/ContactFluxTransfer.hpp"
#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<std::vector<ContactFluxTransfer>, std::string> partitionContactFluxes(
    std::vector<SelectedContactFlux> selected);
} // namespace derivean::simulation::transfer::detail
