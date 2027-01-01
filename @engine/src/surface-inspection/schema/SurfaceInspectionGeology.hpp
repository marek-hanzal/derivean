#pragma once

#include "surface-inspection/schema/LiveMesoInspectionSample.hpp"
#include "surface-inspection/schema/SurfaceInspectionAnchorSlot.hpp"
#include "surface-inspection/schema/SurfaceInspectionArchetypeWeight.hpp"
#include "surface-inspection/schema/SurfaceInspectionFieldValues.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceInspection {

// Section 2: authoritative column, archetype blend, multiscale fields, anchor slot, and live Meso provenance.
struct SurfaceInspectionGeology {
    std::uint32_t columnIndex = 0U;
    bool archetypeFallback = true;
    std::vector<SurfaceInspectionArchetypeWeight> archetypeWeights;
    SurfaceInspectionFieldValues fields{};
    SurfaceInspectionAnchorSlot anchorSlot{};
    bool liveMesoSamplerAvailable = false;
    LiveMesoInspectionSample liveMeso{};

    [[nodiscard]] bool operator==(const SurfaceInspectionGeology&) const = default;
};

} // namespace derivean::engine::surfaceInspection
