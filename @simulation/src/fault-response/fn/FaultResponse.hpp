#pragma once

#include "fault-response/schema/FaultLoading.hpp"
#include "fault-response/schema/FaultResponseStep.hpp"

#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] bool validFaultResponse(const FaultResponse& response) noexcept;

// One positive interval with constant properties and relative velocity.
[[nodiscard]] std::optional<FaultResponseStep> advanceFaultResponse(const FaultResponse& previous,
                                                                    const FaultLoading& loading) noexcept;

} // namespace derivean::simulation::planet
