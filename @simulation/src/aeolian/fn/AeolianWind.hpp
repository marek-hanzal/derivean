#pragma once

#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/StructuralFabric.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::aeolian {

struct AeolianContext {
    const grid::IcoGrid* grid{};
    tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    std::span<const float> temperature;
    std::span<const float> precipitation;
    double surfaceKelvin{};
    double weatherDatumM{};
    double tropopauseKelvin{};
    double vaporWaterM3{};
    double surfacePressurePa{};
    double co2Bar{};
    double oxygenBar{};
    double landFlora{};
    double lithosphereM{};
    double mantleOmega{};
};

struct AeolianWindStep {
    bool moved{};
};

// Transport loose dry sediment downwind via Shao & Lu (2000) initiation and
// Martin & Kok (2017, 2018) excess-stress saltation (credits/aeolian.md).
// When annualClimate is true, uses ctx.temperature and ctx.precipitation;
// dry intervals without annual climate use ctx.surfaceKelvin with zero rain.
// Caller must ensure ctx.weatherDatumM reflects the current hydrostatic datum.
AeolianWindStep transportSand(AeolianContext& ctx, double years, bool annualClimate,
                              core::Workers* workers = nullptr,
                              std::span<tectonics::SurfaceExchange> exchange = {},
                              std::span<const tectonics::CellFabric> fabric = {});

} // namespace derivean::aeolian
