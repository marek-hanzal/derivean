#pragma once
#include "interaction-transfer/schema/ExactContactBounds.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "refinement-flux/schema/ContactFluxTransfer.hpp"
#include <functional>

namespace derivean::simulation::transfer::detail {
struct SelectedContactFlux {
    ContactFluxTransfer flux;
    ExactContactBounds bounds;
    std::reference_wrapper<const world::ContactPolygon> polygon;
    bool explicitSelection;
};
} // namespace derivean::simulation::transfer::detail
