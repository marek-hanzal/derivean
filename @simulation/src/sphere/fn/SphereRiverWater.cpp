// Cohesive flowing river storage, finite runoff funding and channel sampling on the
// landform detail mesh (380 lines). Filling, draining and lookup share the bank prism integral.
#include "sphere/fn/SphereRiverWater.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "sphere/fn/ChannelProfile.hpp"
#include "sphere/fn/RiverSection.hpp"
#include "sphere/fn/SphereChannelFlow.hpp"
#include "sphere/fn/SphereChannelMesh.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "sphere/fn/SphereLandformFlow.hpp"
#include "ocean/fn/Marine.hpp"
#include "sphere/type/SphereChannels.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::sim {
namespace {

struct BankSide {
    int32_t face{-1};
    uint8_t bankCorner{};
    double runM{}, riseM{}, areaM2{};
};

struct BankSlot {
    int32_t face{-1};
    uint8_t bankCorner{};
};

struct Reach {
    std::array<BankSide, 2> banks;
    RiverSection section;
    RiverSectionFlow water;
    geometry::Vec3 axis;
    double lengthM{};
    double quadratic{}, cubic{};
    int32_t channel{-1};
    std::array<double, 2> uncutRiseM{};
};

double reachVolume(const Reach& reach, double depth) {
    return depth * depth * (reach.quadratic + depth * reach.cubic);
}

bool fitsReach(const Reach& reach, RiverSectionFlow water, double volume, double seconds) {
    const auto& section = reach.section;
    const double width = water.depthM * (section.leftRun / section.leftRise + section.rightRun / section.rightRise);
    // The projected control volume is a one-dimensional reach. Wider overland
    // flow stays in the regional solve along with any prism that cannot fill
    // within the actual interval at its funded depth.
    return water.depthM > 0.0 && width < reach.lengthM && volume <= water.dischargeM3ps * seconds;
}

int32_t receivingCell(const planet::Planet& planet, int32_t outlet, float head) {
    const auto anchor = grid::detailAnchorAt(*planet.landform->grid, outlet);
    int32_t best = -1;
    double bestWeight = 0.0;
    for (size_t k = 0; k < anchor.v.size(); ++k) {
        const int32_t c = anchor.v[k];
        const double fresh = planet.hydrology.freshwaterLevel.empty() ? ocean::DryWaterLevel : planet.hydrology.freshwaterLevel[size_t(c)];
        const double water = std::max(ocean::marineLevelAt(planet, size_t(c)), fresh);
        if (float(water) != head || water <= planet.topography.elevation[size_t(c)] || anchor.w[k] <= bestWeight) continue;
        best = c;
        bestWeight = anchor.w[k];
    }
    return best;
}

BankSide readBank(const grid::DetailGrid& detail, BankSlot slot, std::span<const float> z) {
    const auto v = grid::detailFaceAt(detail, slot.face);
    const int32_t a = v[(slot.bankCorner + 1) % 3], b = v[(slot.bankCorner + 2) % 3], c = v[slot.bankCorner];
    const geometry::Vec3 u = detail.centre[size_t(a)], w = detail.centre[size_t(b)], side = detail.centre[size_t(c)];
    const geometry::Vec3 chord = w - u;
    const double chordSq = dot(chord, chord);
    if (!(chordSq > 0.0)) return {};
    const double along = dot(side - u, chord) / chordSq;
    const double axisZ = std::fma(along, double(z[size_t(b)]) - double(z[size_t(a)]), double(z[size_t(a)]));
    const double rise = double(z[size_t(c)]) - axisZ;
    if (rise <= 0.0) return {};
    const double run = length(side - (u + chord * along)) * geometry::PlanetRadius;
    const double area = geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(u, w, side);
    return {slot.face, slot.bankCorner, run, rise, area};
}

bool overlapsIncision(const SphereChannels& cuts, const grid::DetailGrid& detail, const Reach& reach,
                      geometry::Vec3 from, geometry::Vec3 to) {
    if (cuts.faceOffsets.empty()) return false;
    const auto& left = reach.banks[0];
    const auto& right = reach.banks[1];
    const std::array faces{left.face / 16, right.face / 16};
    const auto occupied = [&](int32_t f) { return cuts.faceOffsets[size_t(f)] != cuts.faceOffsets[size_t(f) + 1]; };
    if (!occupied(faces[0]) && !occupied(faces[1])) return false;
    const SphereChannel footprint{{from, to,
        detail.centre[size_t(grid::detailFaceAt(detail, left.face)[left.bankCorner])],
        detail.centre[size_t(grid::detailFaceAt(detail, right.face)[right.bankCorner])]}};
    for (const int32_t f : faces)
        for (uint32_t slot = cuts.faceOffsets[size_t(f)]; slot < cuts.faceOffsets[size_t(f) + 1]; ++slot)
            if (sphereChannelsOverlap(footprint, cuts.cuts[cuts.faceIndices[slot]])) return true;
    return false;
}

std::vector<Reach> resolveReaches(const planet::Planet& planet, double seconds, core::Workers* workers) {
    const auto& detail = *planet.landform->grid;
    const auto columns = readSphereRiverTerrain(planet, workers);
    const auto drainage = routeLandformChannels(detail, columns, planet.landform->relief, workers);
    const auto& z = drainage.elevation;
    const auto& cuts = planet.landform->channels;
    const int32_t faces = int32_t(detail.coarse->triangles.size() * 16);
    std::vector<std::array<BankSlot, 2>> slots(columns.size());
    const auto scan = [&](int begin, int end) {
        for (int32_t f = begin; f < end; ++f) {
            const auto v = grid::detailFaceAt(detail, f);
            if (std::any_of(v.begin(), v.end(), [&](int32_t i) {
                    return !columns[size_t(i)].stableBasin || columns[size_t(i)].submerged;
                })) continue;
            // Each orientation of the selected edge has exactly one face.
            // The scans of opposite faces write separate slots.
            for (int k = 0; k < 3; ++k) {
                const int32_t a = v[size_t(k)], b = v[size_t((k + 1) % 3)];
                const uint8_t bank = uint8_t((k + 2) % 3);
                if (drainage.reach[size_t(a)].downstream == b) slots[size_t(a)][0] = {f, bank};
                if (drainage.reach[size_t(b)].downstream == a) slots[size_t(b)][1] = {f, bank};
            }
        }
    };
    if (workers && faces >= 8192) workers->parallelFor(faces, scan, 4096);
    else scan(0, faces);

    std::vector<Reach> reaches;
    for (size_t i = 0; i < slots.size(); ++i) {
        const auto& [aSlot, bSlot] = slots[i];
        if (aSlot.face < 0 || bSlot.face < 0) continue;
        const BankSide left = readBank(detail, aSlot, z), right = readBank(detail, bSlot, z);
        if (left.face < 0 || right.face < 0) continue;
        const auto& drain = drainage.reach[i];
        if (drain.outlet < 0) continue;
        const int32_t outlet = receivingCell(planet, drain.outlet, columns[size_t(drain.outlet)].head);
        if (outlet < 0) continue;
        const int32_t j = drain.downstream;
        const geometry::Vec3 a = detail.centre[i], b = detail.centre[size_t(j)];
        const double lengthM = length(a - b) * geometry::PlanetRadius;
        if (!(lengthM > 0.0)) continue;
        Reach reach{{left, right}, {left.runM, right.runM, left.riseM, right.riseM, (double(z[i]) - z[size_t(j)]) / lengthM},
                    {}, normalized(cross(a, b)), lengthM};
        for (const BankSide& bank : reach.banks) {
            reach.quadratic += bank.areaM2 / bank.riseM;
            reach.cubic -= bank.areaM2 / (3.0 * bank.riseM * bank.riseM);
        }
        reach.water = solveRiverSection(reach.section, drain.dischargeM3Yr / astronomy::JulianYear);
        const double volume = reachVolume(reach, reach.water.depthM);
        if (fitsReach(reach, reach.water, volume, seconds) && (!cuts || !overlapsIncision(*cuts, detail, reach, a, b)))
            reaches.push_back(reach);
    }

    // At a bend or junction a face can border two candidate reaches. Assign
    // the face once; the weaker unresolved flow remains in the regional route.
    std::stable_sort(reaches.begin(), reaches.end(), [](const Reach& a, const Reach& b) {
        return a.water.dischargeM3ps > b.water.dischargeM3ps;
    });
    std::vector<uint8_t> claimed(static_cast<size_t>(faces), 0);
    size_t kept = 0;
    for (const Reach& reach : reaches) {
        const int32_t a = reach.banks[0].face, b = reach.banks[1].face;
        if (claimed[size_t(a)] || claimed[size_t(b)]) continue;
        claimed[size_t(a)] = claimed[size_t(b)] = 1;
        reaches[kept++] = reach;
    }
    reaches.resize(kept);
    if (cuts) {
        for (const auto& routed : routeSphereChannelWater(planet, columns, drainage)) {
            const int32_t outlet = receivingCell(planet, routed.fineOutlet, columns[size_t(routed.fineOutlet)].head);
            if (outlet < 0) continue;
            const Reach reach{{}, routed.section, routed.water, routed.axis, routed.lengthM,
                              routed.quadraticM, routed.cubic, int32_t(routed.channel), routed.uncutRiseM};
            if (fitsReach(reach, reach.water, reachVolume(reach, reach.water.depthM), seconds))
                reaches.push_back(reach);
        }
    }
    return reaches;
}

double depthScale(std::span<const Reach> reaches, double inventory) {
    double quadratic = 0.0, cubic = 0.0;
    for (const Reach& reach : reaches) {
        const double depth = reach.water.depthM;
        quadratic += depth * depth * reach.quadratic;
        cubic += depth * depth * depth * reach.cubic;
    }
    if (inventory >= quadratic + cubic) return 1.0;
    double lo = 0.0, hi = 1.0;
    for (int i = 0; i < 53; ++i) {
        const double scale = std::midpoint(lo, hi);
        const double volume = scale * scale * (quadratic + scale * cubic);
        if (volume <= inventory) lo = scale;
        else hi = scale;
    }
    return lo;
}

} // namespace

void drainSphereRivers(planet::Planet& planet) {
    if (!planet.riverWater) return;
    const auto river = std::exchange(planet.riverWater, {});
    if (planet.ocean.marineCellM3.empty()) return;
    for (const auto& receipt : river->receipts) {
        const size_t cell = size_t(receipt.cell);
        if (cell < planet.ocean.marineCellM3.size()) planet.ocean.marineCellM3[cell] = receipt.priorMarineM3;
    }
    for (const auto& restore : river->marineRestores) {
        const size_t cell = size_t(restore.cell);
        if (cell < planet.ocean.oceanWet.size()) planet.ocean.oceanWet[cell] = restore.priorOceanWet;
        if (cell < planet.ocean.marinePoolLevel.size()) planet.ocean.marinePoolLevel[cell] = restore.priorPoolLevel;
    }
    for (const auto& restore : river->freshwaterRestores) {
        const size_t cell = size_t(restore.cell);
        if (cell < planet.hydrology.freshwaterCellM3.size()) planet.hydrology.freshwaterCellM3[cell] = restore.priorFreshM3;
        if (cell < planet.hydrology.freshwaterLevel.size()) planet.hydrology.freshwaterLevel[cell] = restore.priorFreshLevel;
    }
    planet.ocean.surfaceWater = river->priorSurfaceWater;
    planet.ocean.seaLevel = river->priorSeaLevel;
    planet.hydrology.freshwaterVolume = river->priorFreshwaterVolume;
    planet.ocean.marineSourceCell = river->priorMarineSourceCell;
}

void fillSphereRivers(planet::Planet& planet, const SphereRiverFunding& funding, double years, core::Workers* workers) {
    if (!planet.landform || planet.riverWater || !(funding.availableM3 > 0.0) || !(years > 0.0)) return;
    const auto& allowance = funding.marineAllowanceM3;
    if (allowance.size() != planet.ocean.marineCellM3.size()) return;
    const auto& beforeMarine = planet.ocean.marineCellM3;
    double exposed = 0.0;
    for (size_t i = 0; i < beforeMarine.size(); ++i) exposed += std::min(allowance[i], beforeMarine[i]);
    if (exposed <= 0.0) return;
    const double seconds = years * astronomy::JulianYear;
    auto reaches = resolveReaches(planet, seconds, workers);
    const double initialScale = depthScale(reaches, std::min(funding.availableM3, exposed));
    for (Reach& reach : reaches)
        reach.water = riverSectionAtDepth(reach.section, reach.water.depthM * initialScale);
    std::erase_if(reaches, [&](const Reach& reach) {
        return !fitsReach(reach, reach.water, reachVolume(reach, reach.water.depthM), seconds);
    });
    std::vector<double> marine;
    double paid = 0.0;
    double scale = 0.0;
    while (!reaches.empty()) {
        double wanted = 0.0;
        for (const Reach& reach : reaches) wanted += reachVolume(reach, reach.water.depthM);
        if (wanted <= 0.0) return;
        const double share = std::min({1.0, wanted / exposed, funding.availableM3 / exposed});
        marine = beforeMarine;
        paid = 0.0;
        for (size_t i = 0; i < marine.size(); ++i) {
            const double before = marine[i];
            const double debit = share * std::min(allowance[i], before);
            marine[i] -= debit;
            if (before - marine[i] > debit) marine[i] = std::nextafter(marine[i], before);
            paid += before - marine[i];
        }
        if (paid <= 0.0) return;
        scale = depthScale(reaches, paid);
        const size_t beforeCount = reaches.size();
        std::erase_if(reaches, [&](const Reach& reach) {
            const RiverSectionFlow water = riverSectionAtDepth(reach.section, reach.water.depthM * scale);
            return !fitsReach(reach, water, reachVolume(reach, water.depthM), seconds);
        });
        if (reaches.size() == beforeCount) break;
    }
    if (reaches.empty()) return;

    const auto savedMarine = beforeMarine;
    const auto beforeOceanWet = planet.ocean.oceanWet;
    const auto beforePoolLevel = planet.ocean.marinePoolLevel;
    const auto beforeFreshM3 = planet.hydrology.freshwaterCellM3;
    const auto beforeFreshLevel = planet.hydrology.freshwaterLevel;
    auto storage = std::make_shared<SphereRiverWater>();
    if (planet.landform->channels) storage->channels.resize(planet.landform->channels->cuts.size());
    storage->priorSurfaceWater = planet.ocean.surfaceWater;
    storage->priorSeaLevel = planet.ocean.seaLevel;
    storage->priorFreshwaterVolume = planet.hydrology.freshwaterVolume;
    storage->priorMarineSourceCell = planet.ocean.marineSourceCell;
    for (const Reach& reach : reaches) {
        const RiverSectionFlow water = riverSectionAtDepth(reach.section, reach.water.depthM * scale);
        if (reach.channel >= 0) {
            const std::array wetted{
                reach.section.leftRun * water.depthM / reach.section.leftRise,
                reach.section.rightRun * water.depthM / reach.section.rightRise};
            storage->channels[size_t(reach.channel)] = {reach.uncutRiseM, wetted, water.depthM,
                                                        reach.axis * water.speedMps};
        } else {
            for (const BankSide& bank : reach.banks)
                storage->banks.push_back({bank.face, bank.bankCorner, bank.riseM, water.depthM, bank.runM,
                                          reach.axis * water.speedMps});
        }
    }
    storage->volumeM3 = paid;
    std::sort(storage->banks.begin(), storage->banks.end(),
        [](const SphereRiverBank& a, const SphereRiverBank& b) { return a.face < b.face; });
    storage->coarseFaces.resize(planet.grid->triangles.size() + 1);
    storage->supported.resize(size_t(planet.grid->cells));
    for (const auto& bank : storage->banks) {
        const int32_t face = bank.face / 16;
        ++storage->coarseFaces[size_t(face + 1)];
        for (const int32_t corner : planet.grid->triangles[size_t(face)].v) storage->supported[size_t(corner)] = 1;
    }
    std::partial_sum(storage->coarseFaces.begin(), storage->coarseFaces.end(), storage->coarseFaces.begin());
    planet.ocean.marineCellM3 = std::move(marine);
    planet.riverWater = storage;
    if (!ocean::settleMarineDrawdownFast(planet, false))
        ocean::settleStandingWater(planet, false, false);
    // Record exact pre-river values for every modified cell so drainSphereRivers restores
    // the pre-river standing equilibrium bit-for-bit without pumping ocean water into lakes.
    for (size_t i = 0; i < savedMarine.size(); ++i) {
        if (planet.ocean.marineCellM3[i] != savedMarine[i]) storage->receipts.push_back({int32_t(i), savedMarine[i]});
        const uint8_t priorWet = i < beforeOceanWet.size() ? beforeOceanWet[i] : 0;
        const double priorPool = i < beforePoolLevel.size() ? beforePoolLevel[i] : ocean::DryWaterLevel;
        if ((i < planet.ocean.oceanWet.size() && planet.ocean.oceanWet[i] != priorWet)
            || (i < planet.ocean.marinePoolLevel.size() && planet.ocean.marinePoolLevel[i] != priorPool)) {
            storage->marineRestores.push_back({int32_t(i), priorPool, priorWet});
        }
        const double priorFreshM3 = i < beforeFreshM3.size() ? beforeFreshM3[i] : 0.0;
        const double priorFreshLvl = i < beforeFreshLevel.size() ? beforeFreshLevel[i] : ocean::DryWaterLevel;
        if ((i < planet.hydrology.freshwaterCellM3.size() && planet.hydrology.freshwaterCellM3[i] != priorFreshM3)
            || (i < planet.hydrology.freshwaterLevel.size() && planet.hydrology.freshwaterLevel[i] != priorFreshLvl)) {
            storage->freshwaterRestores.push_back({int32_t(i), priorFreshM3, priorFreshLvl});
        }
    }
}

RiverWaterSample sampleSphereRiver(const planet::Planet& planet, const grid::TriangleSample& coarse,
                                  geometry::Vec3 direction, double footprintM, int32_t coarseFace) {
    if (!planet.riverWater || !planet.landform) return {};
    const auto& storage = *planet.riverWater;
    const auto& cuts = planet.landform->channels;
    if (cuts && !cuts->supported.empty() && storage.channels.size() == cuts->cuts.size() &&
        cuts->supported[size_t(coarse.v[0])] && cuts->supported[size_t(coarse.v[1])] &&
        cuts->supported[size_t(coarse.v[2])]) {
        const int32_t cf = coarseFace >= 0 ? coarseFace : grid::coarseFaceOf(*planet.grid, coarse.v);
        for (uint32_t slot = cuts->faceOffsets[size_t(cf)]; slot < cuts->faceOffsets[size_t(cf) + 1]; ++slot) {
            const uint32_t i = cuts->faceIndices[slot];
            const auto& water = storage.channels[i];
            if (water.depthM <= 0.0 || footprintM > std::max(water.wettedRunM[0], water.wettedRunM[1])) continue;
            const auto& channel = cuts->cuts[i];
            const double incision = std::accumulate(channel.depthM.begin(), channel.depthM.end(), 0.0);
            for (int side = 0; side < 2; ++side) {
                if (footprintM > water.wettedRunM[size_t(side)]) continue;
                const auto point = sphereChannelWeights(channel, side, direction);
                if (!point.inside) continue;
                const double depth = sampleChannelWaterDepth(point.bary, channel.fraction[size_t(side)], incision,
                                                             water.uncutRiseM[size_t(side)], water.depthM);
                if (depth > 0.0) return {depth, cross(water.flowAxis, direction)};
            }
        }
    }
    if (storage.supported.empty() || !storage.supported[size_t(coarse.v[0])] ||
        !storage.supported[size_t(coarse.v[1])] || !storage.supported[size_t(coarse.v[2])]) return {};
    const auto& detail = *planet.landform->grid;
    if (footprintM > 0.5 * detail.meanSpacing) return {};
    int32_t face = -1;
    const auto fine = grid::locateDetailTriangle(detail, coarse, &face, coarseFace);
    const auto begin = storage.banks.begin() + storage.coarseFaces[size_t(face / 16)];
    const auto end = storage.banks.begin() + storage.coarseFaces[size_t(face / 16 + 1)];
    const auto bank = std::lower_bound(begin, end, face,
        [](const SphereRiverBank& candidate, int32_t id) { return candidate.face < id; });
    if (bank == end || bank->face != face) return {};
    const double fraction = bank->depthM / bank->riseM;
    if (footprintM > bank->runM * fraction) return {};
    const double depth = bank->depthM - bank->riseM * fine.w[bank->bankCorner];
    if (depth <= 0.0) return {};
    return {depth, cross(bank->flowAxis, direction)};
}

} // namespace derivean::sim
