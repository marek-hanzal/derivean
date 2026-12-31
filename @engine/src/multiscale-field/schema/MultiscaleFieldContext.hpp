#pragma once

#include "multiscale-field/schema/MesoFieldSample.hpp"
#include "multiscale-field/schema/RegionalFieldSample.hpp"
#include "multiscale-field/schema/SiteFieldSample.hpp"

namespace derivean::engine::multiscaleField {

// Flat multi-scale geometric context evaluated on-demand at a 3D surface point without persistent hierarchical trees.
struct MultiscaleFieldContext {
    RegionalFieldSample regional{};
    MesoFieldSample meso{};
    SiteFieldSample site{};

    bool operator==(const MultiscaleFieldContext&) const = default;
};

} // namespace derivean::engine::multiscaleField
