// Area-conservative spatial filtering of finer grids onto the ~223 km NOAA ETOPO1
// reference scale via Jones (1999) spherical Voronoi overlap remapping.
#include "geomorphology/fn/Hypsometry.hpp"

#include "geomorphology/constant/EarthL5Reference.hpp"
#include "grid/fn/GridRemap.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "ocean/constant/SeaLevel.hpp"

#include <algorithm>
#include <vector>

namespace derivean::geomorphology::detail {

struct FilteredHypsometryStorage {
    std::shared_ptr<const grid::IcoGrid> grid;
    tectonics::CrustState crust;
    rheology::LidState lid;
    isostasy::TopographyState topography;
    ocean::OceanState ocean;
    std::vector<double> freshwaterLevel;
    double lithosphereM{};

    [[nodiscard]] HypsometryInput view() const {
        return {grid.get(), crust, lid, topography, ocean, lithosphereM, freshwaterLevel};
    }
};

FilteredHypsometryStorage regridToEarthReferenceFilter(const HypsometryInput& src) {
    FilteredHypsometryStorage out;
    out.grid = grid::cachedIcoGrid(EarthReferenceGridLevel);
    out.lithosphereM = src.lithosphereM;
    const auto srcGrid = grid::cachedIcoGrid(src.grid->level);
    const auto plan = grid::cachedTypedRemapPlan<grid::TectonicTag, grid::ReferenceTag>(srcGrid, out.grid);
    const std::size_t nSrc = std::size_t(src.grid->cells);
    const std::size_t nDst = std::size_t(out.grid->cells);

    grid::GridField<grid::TectonicTag, double> srcElev(nSrc);
    grid::GridField<grid::ReferenceTag, double> dstElev(nDst);
    for (std::size_t i = 0; i < nSrc; ++i) srcElev.raw()[i] = double(src.topography.elevation[i]);
    grid::remapAreaDensity(*plan, srcElev.cspan(), dstElev.span());
    out.topography.elevation.resize(nDst);
    for (std::size_t j = 0; j < nDst; ++j) out.topography.elevation[j] = float(dstElev.raw()[j]);

    out.ocean.seaLevel = src.ocean.seaLevel;
    out.ocean.surfaceWater = src.ocean.surfaceWater;
    out.ocean.salinity = src.ocean.salinity;
    if (src.ocean.oceanWet.size() == nSrc) {
        grid::GridField<grid::ReferenceTag, grid::BoolCoverage> wetCov(nDst);
        grid::remapBoolCoverage(*plan, grid::GridSpan<grid::TectonicTag, const uint8_t>{src.ocean.oceanWet},
                                wetCov.span());
        out.ocean.oceanWet.resize(nDst);
        for (std::size_t j = 0; j < nDst; ++j)
            out.ocean.oceanWet[j] = uint8_t(wetCov.raw()[j].share >= 0.5 ? 1 : 0);
    }
    if (src.ocean.marineCellM3.size() == nSrc && !out.ocean.oceanWet.empty()) {
        out.ocean.marineCellM3.resize(nDst);
        grid::remapExtensive(*plan, grid::GridSpan<grid::TectonicTag, const double>{src.ocean.marineCellM3},
                             grid::GridSpan<grid::ReferenceTag, double>{out.ocean.marineCellM3});
        // Keep coastal land cells (wetCov < 0.5) unflooded in MeasureHypsometry::isMarineFlooded.
        for (std::size_t j = 0; j < nDst; ++j)
            if (!out.ocean.oceanWet[j]) out.ocean.marineCellM3[j] = 0.0;
    }
    if (src.ocean.marinePoolLevel.size() == nSrc)
        out.ocean.marinePoolLevel.assign(nDst, ocean::DryWaterLevel);

    const auto remapExt = [&](const std::vector<double>& in, std::vector<double>& dst) {
        if (in.size() != nSrc) return;
        dst.resize(nDst);
        grid::remapExtensive(*plan, grid::GridSpan<grid::TectonicTag, const double>{in},
                             grid::GridSpan<grid::ReferenceTag, double>{dst});
    };
    remapExt(src.crust.felsic, out.crust.felsic);
    remapExt(src.crust.basalt, out.crust.basalt);
    remapExt(src.crust.sediment, out.crust.sediment);
    remapExt(src.crust.basaltSediment, out.crust.basaltSediment);

    const auto remapFloatDensity = [&](const std::vector<float>& in, std::vector<float>& dst) {
        if (in.size() != nSrc) return;
        grid::GridField<grid::TectonicTag, double> s(nSrc);
        grid::GridField<grid::ReferenceTag, double> d(nDst);
        for (std::size_t i = 0; i < nSrc; ++i) s.raw()[i] = double(in[i]);
        grid::remapAreaDensity(*plan, s.cspan(), d.span());
        dst.resize(nDst);
        for (std::size_t j = 0; j < nDst; ++j) dst[j] = float(d.raw()[j]);
    };
    remapFloatDensity(src.lid.solidLid, out.lid.solidLid);
    remapFloatDensity(src.crust.cratonKeel, out.crust.cratonKeel);
    out.freshwaterLevel.assign(nDst, ocean::DryWaterLevel);
    return out;
}

Hypsometry measureRegriddedHypsometry(const HypsometryInput& src, Hypsometry (*measureFn)(const HypsometryInput&)) {
    const auto filtered = regridToEarthReferenceFilter(src);
    Hypsometry h = measureFn(filtered.view());
    h.icoLevel = src.grid->level;
    h.regriddedToReference = true;
    return h;
}

} // namespace derivean::geomorphology::detail
