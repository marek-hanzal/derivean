#include "grid/type/PlanetaryGrids.hpp"

#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/GridRemap.hpp"
#include "grid/fn/IcoGrid.hpp"

#include <array>
#include <cassert>
#include <mutex>

namespace derivean::grid {

std::shared_ptr<const IcoGrid> cachedIcoGrid(int level) {
    assert(level >= 0 && level <= 7);
    static std::mutex cacheMutex;
    static std::array<std::shared_ptr<const IcoGrid>, 8> cache{};
    std::lock_guard<std::mutex> lock(cacheMutex);
    auto& slot = cache[std::size_t(level)];
    if (!slot) slot = std::make_shared<const IcoGrid>(makeIcoGrid(level));
    return slot;
}

PlanetaryGrids makePlanetaryGrids(PlanetaryGridSpec spec) {
    assert(spec.synopticLevel >= 0 && spec.synopticLevel <= 7);
    assert(spec.tectonicLevel >= 0 && spec.tectonicLevel <= 7);
    assert(spec.catchmentLevel >= spec.tectonicLevel && spec.catchmentLevel <= 7);
    assert(spec.catchmentLevel - spec.tectonicLevel <= 2);
    PlanetaryGrids grids;
    grids.spec = spec;
    grids.synoptic = cachedIcoGrid(spec.synopticLevel);
    grids.tectonic = cachedIcoGrid(spec.tectonicLevel);
    grids.catchment = cachedIcoGrid(spec.catchmentLevel);
    grids.catchmentDetail = makeDetailGrid(grids.tectonic, spec.catchmentLevel);
    if (spec.synopticLevel != spec.tectonicLevel)
        grids.tectonicToSynoptic = cachedTypedRemapPlan<TectonicTag, SynopticTag>(grids.tectonic, grids.synoptic);
    return grids;
}

} // namespace derivean::grid
