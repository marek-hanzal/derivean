#pragma once

#include "weather/type/SpectralAir.hpp"
#include "weather/type/StormCell.hpp"
#include "weather/type/WeatherContext.hpp"

#include <limits>
#include <utility>

namespace derivean::weather {

// Observer-independent deterministic tornado state anchored strictly to its parent supercell on S² (DREV-017).
struct SupercellTornado {
    bool active{};
    geometry::Vec3 unitPos{};
    double strength{};
    double radius{};
    double touchdown{};
    double ropeOut{};
    double spinSign{1.0};
};

// Seeds initial active global hurricanes, extratropical comma cyclones, and severe continental supercells
// directly from the planet's live ocean temperature, land mask, and baroclinic storm tracks.
void initStormSystems(SpectralAir& air, const SpectralAirContext& ctx);

// Advances every storm cell on S²: T42 steering + Coriolis beta-drift, WISHE warm-ocean intensification /
// landfall decay, baroclinic occlusion, diurnal supercell growth, retirement, and organic new storm genesis.
// Optional `stepEndTime` anchors `StormCell::centerTime` to the calendar clock (DREV-017).
void stepStormSystems(SpectralAir& air, const SpectralAirContext& ctx, double dt,
                      double stepEndTime = std::numeric_limits<double>::quiet_NaN());

// Evaluates exact analytic Holland hurricane vortex + spiral rainbands + pinhole eye, extratropical comma head
// + cold front + dry slot, and supercell mesocyclone + downwind anvil at any unit ECEF direction `u`.
StormContribution sampleStormSystems(const SpectralAir& air, geometry::Vec3 u);

// Pure deterministic supercell tornado lifecycle & ground track on S² (independent of observer position/path; DREV-017).
SupercellTornado sampleSupercellTornado(const StormCell& sc, double timeSeconds);

// Cyclonic horizontal tangent vector in local (+X = East, +Z = South) given inward radial unit (rx, rz)
// and hemisphere spinSign (+1 = NH CCW, -1 = SH CW; matches StormSystems wind & TornadoVault visuals; DREV-017).
inline std::pair<double, double> cyclonicTangentLocal(double rxInward, double rzInward, double spinSign) {
    return {-spinSign * rzInward, spinSign * rxInward};
}

} // namespace derivean::weather
