#pragma once

#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

// Cloos (1993) Fig. 6 & Table 1 collisional-jam felsic thickness against mature oceanic plate
// (H_eq = 95 km, Stein & Stein 1992; credits/planet.md).
inline constexpr double OceanicEquilibriumLidM = 95'000.0;
// Christensen & Mooney (1995) Table 3 mean continental shield thickness and Jordan (1978) /
// Lee et al. (2011) Archean cratonic tectosphere depth (credits/planet.md).
inline constexpr double ContinentalShieldCrustM = 41'500.0;
inline constexpr double CratonTectosphereDepthM = 250'000.0;
// Wet-quartz brittle-ductile transition isotherm (Beaumont et al. 2004; Burov & Diament 1995).
inline constexpr double WetQuartzDuctileK = 600.0;

struct CrustExchangeBlockResult {
    double remeltedWater{};
    double founderedWater{};
    double dewateredSurface{};
    double returnedBasalt{};
    double lidVolume{};
    double surfaceArea{};
    std::vector<std::pair<std::size_t, double>> surfaceWater;
};

struct CrustExchangeContext {
    double dtYears{};
    double seconds{};
    double basalDiffSqM2{};
    double radScale{};
    bool hasLid{};
    bool hasAltered{};
    bool hasMantleTemp{};
    bool hasDamage{};
    bool placeWater{};
};

struct ColumnLoad;

void evolveCratonKeelAndLid(planet::Planet& planet, std::size_t idx, const ColumnLoad& column,
                            double area, double rigidDepth, double remelted, double founderedBasalt,
                            double founderedResidue, double mTemp, double ambientK, double surfaceK,
                            double lidBaseK, const CrustExchangeContext& ctx, CrustExchangeBlockResult& res);

void exchangeCrustCell(planet::Planet& planet, std::size_t idx, const CrustExchangeContext& ctx,
                       CrustExchangeBlockResult& res);

void stepCrustChannelFlow(planet::Planet& planet, double dtYears, double seconds, double radScale,
                          core::Workers* workers);

} // namespace derivean::tectonics
