#pragma once

#include "Png.hpp"

#include "astronomy/constant/Sky.hpp"
#include "carbon/fn/Carbon.hpp"
#include "channels/fn/ChannelMesh.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "landform/fn/LandformSample.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "tectonics/fn/Crust.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <string>
#include <vector>

namespace derivean::forensic {

struct ConservationErrors {
    double rock{};
    double water{};
    double carbon{};
    double calcium{};
    double maxErr() const noexcept { return std::max({rock, water, carbon, calcium}); }
};

inline ConservationErrors measureConservation(const planet::Planet& p) {
    const auto cv = planet::planetCarbonView(p);
    return {
        tectonics::rockBudgetError(planet::planetRockBudgetInput(p)),
        planet::waterBudgetError(p),
        carbon::carbonBudgetError(cv),
        carbon::calciumBudgetError(cv),
    };
}

struct CellForensicSample {
    int cell{-1};
    double elevationM{};
    double seaLevelM{};
    double elevAslM{};
    double felsicKm{};
    double basaltKm{};
    double sedimentKm{};
    double basaltSedimentKm{};
    double magmaticKm{};
    double alteredKm{};
    double iceM{};
    double freshwaterM{};
    double marineM{};
    double lidM{};
    double speedCmYr{};
    double divergencePerYr{};
    double strainRatePerS{};
    double damage{};
    double arcSupply{};
    double mantleTempK{};
    double dynamicTopoM{};
    double oceanSstK{};
    double oceanSalinityKgM3{};
    double landformReliefM{};
    double channelReliefM{};
    bool oceanWet{false};
};

// Samples authoritative per-cell physical fields plus fine-grid landform & channel relief at the
// exact requested unit vector `sampleU` (falls back to `p.grid->centre[cell]` only if `sampleU` is zero).
// When `stagedLandform != nullptr`, samples the live staged landform relief without gating on `active`.
inline CellForensicSample sampleCellForensic(const planet::Planet& p, int cell,
                                             geometry::Vec3 sampleU = {},
                                             const landform::Landform* stagedLandform = nullptr) {
    CellForensicSample s{};
    if (!p.grid || cell < 0 || cell >= p.grid->cells) return s;
    const size_t i = size_t(cell);
    const double area = p.grid->area[i];
    const double invAreaKm = area > 0.0 ? (1.0 / (area * 1000.0)) : 0.0;
    const double invAreaM = area > 0.0 ? (1.0 / area) : 0.0;
    s.cell = cell;
    s.elevationM = i < p.topography.elevation.size() ? double(p.topography.elevation[i]) : 0.0;
    s.seaLevelM = p.ocean.seaLevel;
    const bool hasOcean = p.ocean.surfaceWater > 0.0 && p.ocean.seaLevel > ocean::DryWaterLevel * 0.5;
    s.elevAslM = hasOcean ? (s.elevationM - p.ocean.seaLevel) : s.elevationM;
    s.oceanWet = hasOcean && i < p.ocean.oceanWet.size() && p.ocean.oceanWet[i] != 0;
    if (i < p.crust.felsic.size()) s.felsicKm = p.crust.felsic[i] * invAreaKm;
    if (i < p.crust.basalt.size()) s.basaltKm = p.crust.basalt[i] * invAreaKm;
    if (i < p.crust.sediment.size()) s.sedimentKm = p.crust.sediment[i] * invAreaKm;
    if (i < p.crust.basaltSediment.size()) s.basaltSedimentKm = p.crust.basaltSediment[i] * invAreaKm;
    if (i < p.crust.magmaticCrust.size()) {
        const auto& m = p.crust.magmaticCrust[i];
        s.magmaticKm = (m.intrusion.volume + m.felsic.volume + m.lava.volume) * invAreaKm;
    }
    if (i < p.crust.alteredCrust.size()) {
        const auto& a = p.crust.alteredCrust[i];
        s.alteredKm = (tectonics::granuliteVolume(a.granulite) + tectonics::residueVolume(a.residue)) * invAreaKm;
    }
    if (i < p.ice.thicknessM.size()) s.iceM = p.ice.thicknessM[i];
    if (i < p.hydrology.freshwaterCellM3.size()) s.freshwaterM = p.hydrology.freshwaterCellM3[i] * invAreaM;
    if (i < p.ocean.marineCellM3.size()) s.marineM = p.ocean.marineCellM3[i] * invAreaM;
    if (i < p.lid.solidLid.size()) s.lidM = double(p.lid.solidLid[i]);
    if (i < p.lid.velocity.size()) s.speedCmYr = geometry::length(p.lid.velocity[i]) * 100.0;
    if (i < p.lid.divergence.size()) s.divergencePerYr = double(p.lid.divergence[i]);
    if (i < p.lid.strainRate.size()) s.strainRatePerS = double(p.lid.strainRate[i]) / astronomy::JulianYear;
    if (i < p.tectonics.damage.size()) s.damage = double(p.tectonics.damage[i]);
    if (i < p.tectonics.arcSupply.size()) s.arcSupply = p.tectonics.arcSupply[i].basalt * invAreaKm;
    if (i < p.mantleTemp.size()) s.mantleTempK = double(p.mantleTemp[i]);
    if (i < p.mantle.dynamicTopographyM.size()) s.dynamicTopoM = double(p.mantle.dynamicTopographyM[i]);
    if (i < p.ocean.seaSurfaceTemp.size()) s.oceanSstK = double(p.ocean.seaSurfaceTemp[i]);
    if (i < p.ocean.oceanSalinity.size()) s.oceanSalinityKgM3 = double(p.ocean.oceanSalinity[i]);
    const landform::Landform* lfPtr = stagedLandform ? stagedLandform : p.landform.get();
    if (lfPtr && lfPtr->grid && !lfPtr->relief.empty()) {
        const geometry::Vec3 u = geometry::dot(sampleU, sampleU) > 0.25 ? geometry::normalized(sampleU) : p.grid->centre[i];
        int32_t coarseFace = -1;
        const auto tri = grid::locateTriangleUnit(*p.grid, u, cell, &coarseFace);
        double broadM = 0.0;
        if (stagedLandform) {
            // Unfinalized staged Landform buffers do not populate `active` until `placeRegionalExchange`;
            // interpolate `relief` directly at `u` so advect/route/evolve substages read live staged relief.
            const auto fine = grid::locateDetailTriangle(*lfPtr->grid, tri, nullptr, coarseFace);
            for (size_t k = 0; k < fine.v.size(); ++k) {
                const auto& r = lfPtr->relief[size_t(fine.v[k])];
                broadM += fine.w[k] * (double(r[0]) + double(r[1]) + double(r[2]) + double(r[3]));
            }
        } else {
            const auto lf = landform::sampleLandformLayers(*lfPtr, tri, coarseFace);
            broadM = double(lf[0]) + double(lf[1]) + double(lf[2]) + double(lf[3]);
        }
        double channelM = 0.0;
        if (lfPtr->channels && !lfPtr->channels->cuts.empty()) {
            const auto ch = (!lfPtr->channels->supported.empty() && lfPtr->grid->coarse)
                ? channels::sampleChannelTerrain(*lfPtr->channels, *lfPtr->grid->coarse, tri, u, 0.0, coarseFace, 1.0)
                : channels::sampleStagedChannelTerrain(*lfPtr->channels, u, 0.0, 1.0);
            channelM = double(ch.layers[0]) + double(ch.layers[1]) + double(ch.layers[2]) + double(ch.layers[3]);
        }
        s.channelReliefM = channelM;
        s.landformReliefM = broadM + channelM;
    }
    return s;
}

inline void writeLocalFieldCrops(const planet::Planet& p, geometry::Vec3 center,
                                 double radiusKm, const std::string& outDir) {
    if (!p.grid || outDir.empty()) return;
    std::error_code ec;
    std::filesystem::create_directories(outDir, ec);
    constexpr int S = 160;
    const geometry::Vec3 up = geometry::normalized(center);
    const geometry::Vec3 ref = std::abs(up.z) < 0.9 ? geometry::Vec3{0, 0, 1} : geometry::Vec3{1, 0, 0};
    const geometry::Vec3 east = geometry::normalized(geometry::cross(ref, up));
    const geometry::Vec3 north = geometry::cross(up, east);
    const double spanM = std::max(100.0, radiusKm) * 1000.0;
    const grid::IcoGrid& g = *p.grid;
    const bool hasOcean = p.ocean.surfaceWater > 0.0 && p.ocean.seaLevel > ocean::DryWaterLevel * 0.5;

    std::vector<uint8_t> elevImg(size_t(S) * S * 3, 0), felsicImg(size_t(S) * S * 3, 0);
    std::vector<uint8_t> strainImg(size_t(S) * S * 3, 0), lfImg(size_t(S) * S * 3, 0);
    int32_t hint = -1;
    for (int y = 0; y < S; ++y) {
        const double ny = (0.5 - (double(y) + 0.5) / double(S)) * 2.0 * spanM;
        for (int x = 0; x < S; ++x) {
            const double ex = ((double(x) + 0.5) / double(S) - 0.5) * 2.0 * spanM;
            const geometry::Vec3 u = geometry::normalized(up * geometry::PlanetRadius + east * ex + north * ny);
            int32_t coarseFace = -1;
            const auto tri = grid::locateTriangleUnit(g, u, hint, &coarseFace);
            hint = tri.v[0];
            const int cell = tri.v[tri.w[1] > tri.w[0] ? (tri.w[2] > tri.w[1] ? 2 : 1) : (tri.w[2] > tri.w[0] ? 2 : 0)];
            const size_t px = (size_t(y) * S + size_t(x)) * 3;
            const bool cross = (std::abs(x - S / 2) <= 1 && std::abs(y - S / 2) <= 6)
                            || (std::abs(y - S / 2) <= 1 && std::abs(x - S / 2) <= 6);
            auto put = [&](std::vector<uint8_t>& buf, uint8_t r, uint8_t gg, uint8_t b) {
                if (cross) { buf[px] = 255; buf[px + 1] = 40; buf[px + 2] = 40; }
                else { buf[px] = r; buf[px + 1] = gg; buf[px + 2] = b; }
            };
            const bool wet = hasOcean && size_t(cell) < p.ocean.oceanWet.size() && p.ocean.oceanWet[size_t(cell)] != 0;
            const double rel = double(p.topography.elevation[size_t(cell)]) - (hasOcean ? p.ocean.seaLevel : -4000.0);
            if (wet) {
                const double t = std::clamp(-rel / 6000.0, 0.0, 1.0);
                put(elevImg, uint8_t(30 * (1.0 - t)), uint8_t(110 * (1.0 - 0.7 * t)), uint8_t(200 - 110 * t));
            } else {
                const double t = std::clamp(rel / 4000.0, 0.0, 1.0);
                put(elevImg, uint8_t(60 + 185 * t), uint8_t(145 + 75 * t - 60 * t * t), uint8_t(55 + 140 * t * t));
            }
            const double fKm = size_t(cell) < p.crust.felsic.size() ? (p.crust.felsic[size_t(cell)] / g.area[size_t(cell)]) / 1000.0 : 0.0;
            const double ft = std::clamp(fKm / 40.0, 0.0, 1.0);
            put(felsicImg, uint8_t(20 + 235 * ft), uint8_t(25 + 180 * std::sqrt(ft)), uint8_t(45 + 60 * (1.0 - ft)));
            const double strainRaw = size_t(cell) < p.lid.strainRate.size() ? double(p.lid.strainRate[size_t(cell)]) : 0.0;
            const double st = std::clamp(std::log10(std::max(1e-18, strainRaw / astronomy::JulianYear) + 1e-19) + 18.0, 0.0, 4.0) / 4.0;
            put(strainImg, uint8_t(255 * st), uint8_t(220 * st * (1.0 - 0.5 * st)), uint8_t(120 * (1.0 - st)));
            double lfr = 0.0;
            if (p.landform) {
                const auto lf = landform::sampleLandformLayers(*p.landform, tri, coarseFace);
                lfr = double(lf[0]) + double(lf[1]) + double(lf[2]) + double(lf[3]);
            }
            const double lt = std::clamp(0.5 + lfr / 2000.0, 0.0, 1.0);
            put(lfImg, uint8_t(255 * lt), uint8_t(255 * (1.0 - std::abs(2.0 * lt - 1.0))), uint8_t(255 * (1.0 - lt)));
        }
    }
    const std::filesystem::path dir(outDir);
    derivean::tool::writePng((dir / "probe_elev.png").string(), S, S, elevImg);
    derivean::tool::writePng((dir / "probe_felsic.png").string(), S, S, felsicImg);
    derivean::tool::writePng((dir / "probe_strain.png").string(), S, S, strainImg);
    derivean::tool::writePng((dir / "probe_landform.png").string(), S, S, lfImg);
}

} // namespace derivean::forensic
