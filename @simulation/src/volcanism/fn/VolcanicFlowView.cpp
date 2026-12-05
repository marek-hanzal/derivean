#include "volcanism/fn/VolcanicFlow.hpp"

#include "core/fn/Exact.hpp"
#include "volcanism/fn/VolcanicFlowStep.hpp"

#include <algorithm>

namespace derivean::volcanism {

std::vector<VolcanicFlowSample> volcanicFlowsNear(const VolcanicFlowState& state, geometry::Vec3 observer,
                                                  double maxRangeM, size_t limit) {
    std::vector<VolcanicFlowSample> samples;
    if (!state.deposits || limit == 0 || maxRangeM <= 0.0) return samples;
    const double arc = maxRangeM / geometry::PlanetRadius;
    const double cellReach = VolcanicFlowCellM * VolcanicFlowHalfCells * 1.42;
    const double range = 2.0 * core::exact::sin(arc * 0.5);
    const double nearRegion = (maxRangeM + cellReach) / geometry::PlanetRadius;
    for (const auto& [site, region] : state.regions) {
        (void)site;
        const geometry::Vec3 delta = observer - region.anchor.up;
        if (dot(delta, delta) > nearRegion * nearRegion) continue;
        const auto& deposit = *state.deposits->regions[region.depositIndex];
        const auto append = [&](VolcanicFlowKind kind, const auto& field, bool cooling) {
            for (const auto& [cell, body] : field) {
                const double depth = volcanicMobileHeight(kind, body.volumeM3);
                if (depth < 0.001 || body.kelvin < 300.0) continue;
                const geometry::Vec3 dir = volcanicFlowDirection(region.anchor, cell);
                const geometry::Vec3 offset = observer - dir;
                if (dot(offset, offset) > range * range) continue;
                const auto floorIt = region.ground.find(cell);
                if (floorIt == region.ground.end()) continue;
                const auto floor = floorIt->second;
                const auto stamp = volcanicDepositCell(deposit, cell);
                const geometry::Vec3 velocity = region.anchor.east * body.velocityX + region.anchor.south * body.velocityZ;
                const double speed = length(velocity);
                // Mobile fine fraction of the dense current, separate from the source's already
                // budgeted airborne ash. Convert exposed solids per area to optical depth.
                const double suspended = kind == VolcanicFlowKind::Pyroclastic ? depth * 1500.0 * (0.001 + 0.00010 * speed) : 0.0;
                double altitude = floor.altitudeM + stamp.lavaM + stamp.pyroclastM - stamp.iceMeltM - (cooling ? depth : 0.0);
                if (state.overlappingSites.contains(site)) {
                    const auto external = sampleVolcanicDeposit(*state.deposits, dir, 0.0, region.depositIndex);
                    altitude += external.lavaM + external.pyroclastM - external.iceMeltM;
                }
                const double surface = body.surfaceKelvin > 0.0 ? body.surfaceKelvin : body.kelvin;
                const double base = body.baseKelvin > 0.0 ? body.baseKelvin : body.kelvin;
                samples.push_back({dir, altitude, depth, VolcanicFlowCellM * 0.5, surface,
                                   suspended * 5.0, cooling ? geometry::Vec3{} : velocity, kind, region.source, body.kelvin, base});
            }
        };
        append(VolcanicFlowKind::Lava, region.mobile[0], false);
        append(VolcanicFlowKind::Pyroclastic, region.mobile[1], false);
        append(VolcanicFlowKind::Lava, region.cooling, true);
    }
    if (samples.size() <= limit) return samples;
    const auto relevance = [&](const VolcanicFlowSample& sample) {
        return 1.0 - dot(sample.unitDir, observer);
    };
    std::nth_element(samples.begin(), samples.begin() + limit, samples.end(), [&](const auto& a, const auto& b) {
        return relevance(a) < relevance(b);
    });
    samples.resize(limit);
    return samples;
}

} // namespace derivean::volcanism
