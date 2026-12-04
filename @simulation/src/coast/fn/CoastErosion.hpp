#pragma once

#include "tectonics/type/StructuralFabric.hpp"
#include "tectonics/type/SurfaceExchange.hpp"
#include "ocean/fn/Marine.hpp"

#include <span>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }
namespace derivean::ocean { struct OceanState; }
namespace derivean::tectonics { struct CrustState; }

namespace derivean::coast {

struct CoastErosionInput {
    const grid::IcoGrid& grid;
    std::span<const float> elevation;
    ocean::OceanState& ocean;
    ocean::FreshwaterStorage freshwater;
    tectonics::CrustState& crust;
    std::span<const float> damage;
    std::span<const float> temperature;
    double surfaceKelvin{};
    double omega{};
    double& boundWater;
    double& eroded;
    double& deposited;
};

// Retreat and subaqueous deposition on the committed marine shoreline.
// If provided, exchanges accumulate source-equivalent cuts and deposits per cell,
// and fabric accumulates wave-cut coastal retreat and coastal exhumation per cell.
void erodeCoasts(const CoastErosionInput& input, double dtYears, core::Workers* workers = nullptr,
                 std::span<tectonics::SurfaceExchange> exchange = {},
                 std::span<tectonics::CellFabric> fabric = {});

} // namespace derivean::coast
