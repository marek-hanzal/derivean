#include "volcanism/fn/VolcanicTerrain.hpp"

#include "volcanism/fn/VolcanicEvents.hpp"

namespace derivean::volcanism {

void locateVolcanicVents(VolcanicVentContext& ctx) {
    ctx.volcanism.vents.clear();
    if (!ctx.siteInput.nucleated || !ctx.siteInput.grid) return;
    for (const seismology::GeoSite& site : extractVolcanicSites(ctx.siteInput))
        if (site.kind == seismology::GeoEventKind::Eruption) ctx.volcanism.vents.push_back({site});
    // The eruption stores a rock datum. Its live mouth adds flow deposits
    // when queried, so refreshing the datum must exclude those layers.
    for (VolcanicVent& vent : ctx.volcanism.vents) {
        auto& site = vent.site;
        const auto surface = ctx.surface(site.unitDir, 0.0);
        const auto& deposit = surface.deposit;
        site.ventElevationM = surface.ground - deposit.lavaM - deposit.pyroclastM + deposit.iceMeltM;
        site.submarine = surface.water > surface.ground;
    }
}

} // namespace derivean::volcanism
