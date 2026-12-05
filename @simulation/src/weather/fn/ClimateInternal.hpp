#pragma once

#include "geometry/constant/Sphere.hpp"
#include "geometry/type/Vec3.hpp"
#include "grid/type/IcoGrid.hpp"
#include "weather/type/WeatherContext.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::weather {

struct SpectralAir;

inline constexpr double TroposphereDepthM = 10'000.0;        // m, troposphere scale depth H (Held & Hou 1980 §3; Holton & Hakim 2012)
inline constexpr double BruntVaisalaFreqS = 0.01;            // 1/s, standard tropospheric buoyancy frequency N (Holton & Hakim 2012 §2.7.2)
inline constexpr double MoistureResidenceSec = 9.0 * 86400.0; // s, atmospheric water-vapor residence time τ_q ≈ 9 days (Trenberth 1998 §3)
inline constexpr double MoistureTransportSpeedMs = 3.2;      // m/s, net synoptic moisture advection speed (Trenberth 1998 Fig. 6 -> L_q ≈ 2488 km)
inline constexpr double MoistureLengthM = MoistureTransportSpeedMs * MoistureResidenceSec;
inline constexpr int UpwindSteps = 10;
inline constexpr double UpwindStepRad = (MoistureLengthM / double(UpwindSteps)) / geometry::PlanetRadius;

struct UpwindSample {
    std::array<int32_t, 3> v{};
    std::array<float, 3> w{};
};

struct StaticClimateTable {
    double hadleyRad = 0.0;
    std::vector<geometry::Vec3> tradeWind;
    std::vector<UpwindSample> upwindSamples; // UpwindSteps samples per cell along tradeWind
    std::vector<double> convergence;
};

struct UpwindFetch {
    double oceanFetch{};
    double upwindSstAnom{};
    double maxUpwindGround{};
    double sourceHead{};
    int landSteps{};
};

geometry::Vec3 beltWindDirection(geometry::Vec3 u, double hadleyRad);
double zonalConvergenceFactor(double absSinLat, double hadleyRad);
std::shared_ptr<const StaticClimateTable> climateTableFor(const grid::IcoGrid& grid, double hadleyRad, core::Workers* workers);
UpwindFetch traceUpwindFetch(const ClimateContext& ctx, size_t cellIndex, double datum,
                             bool hasFreshwater, bool useStaticUpwind,
                             const StaticClimateTable* staticTable,
                             std::span<const geometry::Vec3> cellWindDir,
                             std::span<const double> cellMarineHead,
                             std::span<const double> cellRefSst,
                             const std::vector<float>* oceanTemperature,
                             std::span<const DirectionalOrographyCell> orography = {});
void diffuseAndClosePrecipitation(ClimateContext& ctx, std::span<const double> cellMarineHead,
                                  double omega, double tMarineFreeze, core::Workers* workers);
void evaluateClimateGrid(ClimateContext& ctx, const SpectralAir* air,
                         const std::vector<float>* oceanTemperature, core::Workers* workers,
                         std::vector<double>* outDatumTemp = nullptr);
void evaluateClimateOnSynoptic(ClimateContext& ctx, const SpectralAir* air,
                               const std::vector<float>* oceanTemperature, core::Workers* workers);

} // namespace derivean::weather
